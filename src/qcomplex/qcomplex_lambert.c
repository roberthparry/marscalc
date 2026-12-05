/**
 * @file qcomplex_lambert.c
 * @brief Double-double evaluation of MARS's defined generalised Lambert sum.
 *
 * Uses principal powers and Eulerian polynomials for non-positive polylogarithm orders. Infinite sections
 * have an absolute geometric/polynomial tail bound independent of cancellation; finite sections support
 * the unit circle away from poles. Constant-base moments collapse directly; order minus one near the unit
 * circle uses a reciprocal recurrence re-anchored every 32 terms. Storage is bounded and local, without a number bridge.
 */
#include <math.h>
#include <stdint.h>

#include "computation-t.h"
#include "qcomplex-t.h"
#define MARS_QCOMPLEX_INTERNAL_ACCESS
#include "qcomplex_internal.h"

static bool lambert_integer(qcomplex_t input, double minimum, double maximum, long *value)
{
    qfloat_t real = qc_real(input);
    if (!qf_eq(qc_imag(input), QF_ZERO) || !qf_eq(real, qf_floor(real)) ||
        !qf_ge(real, qf_from_double(minimum)) || !qf_le(real, qf_from_double(maximum))) return false;
    *value = (long)qf_to_double(real);
    return true;
}

static qcomplex_t lambert_difference(qcomplex_t w)
{
    qcomplex_t difference = qc_sub(w, QC_ONE);
    return qc_div(qci_sqr(difference), w);
}

/* Evaluate the explicitly defined Lambert sum without reducing double-double precision. */
qcomplex_t qc_lambert_S(qcomplex_t a, qcomplex_t q, qcomplex_t z, qcomplex_t weight_value,
                       qcomplex_t order_value, qcomplex_t count_value)
{
    long weight, order, count = 0;
    bool infinite = qf_eq(qc_real(count_value), QF_INF) && qf_eq(qc_imag(count_value), QF_ZERO);
    if (!lambert_integer(weight_value, 0, 64, &weight) || !lambert_integer(order_value, -32, 32, &order) ||
        (!infinite && !lambert_integer(count_value, 0, 100000, &count)) ||
        qc_isnan(a) || qc_isnan(q) || qc_isnan(z) || qc_isinf(a) || qc_isinf(q) || qc_isinf(z)) return QC_NAN;
    if ((!infinite && !count) || qc_eq(a, QC_ZERO)) return QC_ZERO;
    if (qc_eq(q, QC_ZERO)) return QC_NAN;
    qcomplex_t initial = qc_eq(z, QC_ZERO) ? QC_ONE : qc_eq(z, QC_ONE) ? q : qc_exp(qc_mul(z, qc_log(q)));
    qcomplex_t w = qc_mul(a, initial), sum = QC_ZERO;
    double radius = nextafter(qf_to_double(qc_abs(q)), INFINITY);
    double z_size = nextafter(qf_to_double(qc_abs(z)), INFINITY);
    if (infinite && (!(radius < 1) || !isfinite(z_size))) return QC_NAN;
    unsigned p = order < 0 ? (unsigned)-order : 0;
    bool stationary = !infinite && weight <= 1 && qc_eq(q, QC_ONE);
    bool recurrence = !stationary && !infinite && order == -1 && count >= 64 && radius >= 0.999 && radius <= 1.001;
    qcomplex_t moment = qc_make(qf_from_double(count), QF_ZERO);
    if (stationary && weight)
        moment = qc_add(qc_mul(moment, z), qc_make(qf_from_double((double)count * (count - 1) / 2), QF_ZERO));
    qcomplex_t delta = recurrence ? lambert_difference(q) : QC_ZERO;
    qcomplex_t step = recurrence ? qci_pow_uint(q, 32) : QC_ZERO;
    qcomplex_t current = QC_ZERO, next = QC_ZERO;
    qfloat_t coefficients[33] = {QF_ONE};
    for (unsigned j = 1; j <= p; ++j) coefficients[j] = QF_ZERO;
    for (unsigned m = 2; m <= p; ++m)
        for (unsigned j = m - 1; j > 0; --j)
            coefficients[j] = qf_add(qf_mul(coefficients[j], qf_from_double(j + 1)),
                                     qf_mul(coefficients[j - 1], qf_from_double(m - j)));
    size_t limit = infinite ? 100000 : (size_t)count;
    for (size_t n = 0; n < limit; ++n) {
        computation_t *control = computation_current();
        if (control && !computation_checkpoint(control, 1)) return QC_NAN;
        qcomplex_t coordinate = qc_add(z, qc_make(qf_from_double((double)n), QF_ZERO)), li;
        if (recurrence) {
            if (!(n & 31u)) {
                current = lambert_difference(w);
                next = lambert_difference(qc_mul(w, q));
            }
            if (fabs(qf_to_double(current.re)) < 0x1p-16 && fabs(qf_to_double(current.im)) < 0x1p-16) {
                if (n & 31u) w = qc_mul(w, qci_pow_uint(q, (unsigned)n & 31u));
                recurrence = false;
            }
        }
        if (recurrence) {
            li = qci_inv(current);
        } else if (order > 0) li = qc_polylog(qc_make(qf_from_double((double)order), QF_ZERO), w);
        else {
            qcomplex_t polynomial = qc_make(coefficients[p ? p - 1 : 0], QF_ZERO);
            for (unsigned j = p ? p - 1 : 0; j > 0; --j)
                polynomial = qc_add(qc_mul(polynomial, w), qc_make(coefficients[j - 1], QF_ZERO));
            li = qc_div(qc_mul(w, polynomial), qci_pow_uint(qc_sub(QC_ONE, w), p + 1));
        }
        sum = qc_add(sum, qc_mul(stationary ? moment : qci_pow_uint(coordinate, (unsigned)weight), li));
        if (qc_isnan(sum) || qc_isinf(sum)) return QC_NAN;
        if (stationary || (!infinite && n + 1 == (size_t)count)) return sum;
        if (!recurrence && radius < 1 && n > 0) {
            double rho = nextafter(qf_to_double(qc_abs(w)), INFINITY);
            double distance = nextafter((double)n + z_size, INFINITY);
            double ratio = nextafter(radius * pow(1 + 1 / distance, (double)weight), INFINITY);
            if (rho < 1 && ratio < 1) {
                double log_bound = log2(rho) + weight * log2(distance) -
                    (p + 1) * log2(1 - rho) + log2(ratio / (1 - ratio));
                for (unsigned j = 2; j <= p; ++j) log_bound += log2(j);
                if (log_bound + 4 < -110) return sum;
            }
        }
        if (recurrence) {
            if ((n & 31u) == 31u)
                w = qc_mul(w, step);
            else {
                qcomplex_t following = qc_add(qc_sub(qc_add(next, next), current),
                    qc_mul(delta, qc_add(next, qc_make(qf_from_double(2), QF_ZERO))));
                current = next;
                next = following;
            }
        } else
            w = qc_mul(w, q);
    }
    return QC_NAN;
}
