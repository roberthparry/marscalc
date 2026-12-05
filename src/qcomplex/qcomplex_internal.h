/**
 * @file qcomplex_internal.h
 * @brief Private arithmetic, magnitude comparisons and paired evaluations for native complex algorithms.
 *
 * Shares real scaling, reciprocals, guarded magnitude comparisons, specialised squares, integer powers and paired
 * evaluations between complex arithmetic, special-function recurrences and reflection formulas.
 * Consumers within this module define MARS_QCOMPLEX_INTERNAL_ACCESS immediately before inclusion. Other callers
 * should use qcomplex-t.h; no representation details or configurable multiprecision facilities are exposed here.
 */
#ifndef MARS_QCOMPLEX_INTERNAL_H
#define MARS_QCOMPLEX_INTERNAL_H

#if !defined(MARS_QCOMPLEX_INTERNAL_ACCESS) && \
    (!defined(__INTELLISENSE__) || !defined(__INCLUDE_LEVEL__) || __INCLUDE_LEVEL__ > 0)
#error "Private header requires MARS_QCOMPLEX_INTERNAL_ACCESS."
#endif

#include "qcomplex-t.h"

/**
 * @brief Multiply each coordinate by one real double-double factor.
 * @param[in] z Complex operand, passed by value with normalised qfloat components.
 * @param[in] scale Real factor, passed by value with normalised qfloat components.
 * @return By-value scaled operand, using two real products without complex zero cross-products. Native
 * exponent limits apply; overflowing products may produce NaN. No allocation or release is required.
 * @note Reentrant; retains no pointers and does not change precision or global state.
 */
static inline qcomplex_t qci_mul_real(qcomplex_t z, qfloat_t scale) {
    return qc_make(qf_mul(z.re, scale), qf_mul(z.im, scale));
}

/**
 * @brief Multiply each coordinate by one machine-double factor.
 * @param[in] z Complex operand, passed by value with normalised qfloat components.
 * @param[in] scale Real machine-double factor, passed by value.
 * @return By-value scaled operand, using two specialised real-by-double products. Native exponent limits
 * apply; overflowing products may produce NaN. No allocation or release is required.
 * @note Reentrant; retains no pointers and does not change precision or global state.
 */
static inline qcomplex_t qci_mul_double(qcomplex_t z, double scale) {
    return qc_make(qf_mul_double(z.re, scale), qf_mul_double(z.im, scale));
}

/**
 * @brief Divide each coordinate by one real double-double divisor.
 * @param[in] z Complex numerator, passed by value with normalised qfloat components.
 * @param[in] divisor Real divisor, passed by value with normalised qfloat components.
 * @return By-value quotient using two real divisions without squaring the divisor. A zero divisor yields
 * NaN components; other native qfloat division and exponent limits apply. No allocation or release is required.
 * @note Reentrant; retains no pointers and does not change precision or global state.
 */
static inline qcomplex_t qci_div_real(qcomplex_t z, qfloat_t divisor) {
    return qc_make(qf_div(z.re, divisor), qf_div(z.im, divisor));
}

/**
 * @brief Evaluate a complex reciprocal without zero cross-products.
 * @param[in] z Complex denominator, passed by value with normalised finite qfloat components.
 * @return By-value reciprocal. Power-of-two scaling protects extreme finite denominators; the result may
 * underflow to zero or overflow to infinity when a coordinate cannot be represented. Zero or non-finite
 * denominators yield NaN components. No allocation or release is required.
 * @note Reentrant; retains no pointers and does not change precision or global state.
 */
qcomplex_t qci_inv(qcomplex_t z);

/**
 * @brief Test whether a complex magnitude is strictly less than a real bound.
 * @param[in] z Complex value with normalised qfloat components, passed by value.
 * @param[in] bound Normalised real comparison bound, passed by value.
 * @return True for a strict comparison; false for NaN operands. Component bounds and safely scaled squared
 * norms avoid unnecessary magnitude evaluation; close comparisons use the native hypot kernel.
 * @note Reentrant; allocates no storage, retains no pointers and requires no release.
 */
bool qci_abs_lt(qcomplex_t z, qfloat_t bound);

/**
 * @brief Test whether a complex magnitude is less than or equal to a real bound.
 * @param[in] z Complex value with normalised qfloat components, passed by value.
 * @param[in] bound Normalised real comparison bound, passed by value.
 * @return True for an inclusive comparison; false for NaN operands. Shares the guarded magnitude-comparison
 * kernel with qci_abs_lt, including scaled handling at the native exponent limits.
 * @note Reentrant; allocates no storage, retains no pointers and requires no release.
 */
bool qci_abs_le(qcomplex_t z, qfloat_t bound);

/**
 * @brief Test whether a complex magnitude is strictly greater than a real bound.
 * @param[in] z Complex value with normalised qfloat components, passed by value.
 * @param[in] bound Normalised real comparison bound, passed by value.
 * @return True for a strict comparison; false for NaN operands. Uses the same guarded ordering as qci_abs_lt.
 * @note Reentrant; allocates no storage, retains no pointers and requires no release.
 */
bool qci_abs_gt(qcomplex_t z, qfloat_t bound);

/**
 * @brief Test whether a complex magnitude is greater than or equal to a real bound.
 * @param[in] z Complex value with normalised qfloat components, passed by value.
 * @param[in] bound Normalised real comparison bound, passed by value.
 * @return True for an inclusive comparison; false for NaN operands. Uses the same guarded ordering as qci_abs_lt.
 * @note Reentrant; allocates no storage, retains no pointers and requires no release.
 */
bool qci_abs_ge(qcomplex_t z, qfloat_t bound);

/**
 * @brief Square a native complex value using two real double-double products.
 * @param[in] z Borrowed by-value complex operand with normalised qfloat components.
 * @return By-value z squared. Factoring the real part retains close component differences; the imaginary
 * product doubles the smaller component first to avoid premature underflow. Native exponent limitations
 * still apply, and non-finite intermediate arithmetic may produce NaN. No allocation or release is required.
 * @note Reentrant; retains no pointers and does not change precision or global state.
 */
qcomplex_t qci_sqr(qcomplex_t z);

/**
 * @brief Evaluate a non-negative integer power without multiplying an initial unit value.
 * @param[in] z Complex base, passed by value with normalised qfloat components.
 * @param[in] exponent Unsigned exponent; zero returns one, including for a zero base.
 * @return By-value power formed with specialised squares and binary powering. Native arithmetic overflow,
 * underflow and NaN conventions apply. Allocates no storage and retains no pointers.
 * @note Reentrant; intended for this module's power, polygamma and Lambert algorithms.
 */
qcomplex_t qci_pow_uint(qcomplex_t z, unsigned int exponent);

/**
 * @brief Evaluate complex sine and cosine while sharing their real elementary factors.
 * @param[in] z Complex argument within the native elementary evaluation ranges, passed by value.
 * @param[out] sine Required caller-owned destination, distinct from cosine.
 * @param[out] cosine Required caller-owned destination, distinct from sine.
 * @return No value; scalar outputs follow qc_sin and qc_cos, including existing domain and branch conventions.
 * @note Allocates no storage and retains no pointers. Reentrant with separate caller-owned output storage.
 */
void qci_sin_cos(qcomplex_t z, qcomplex_t *sine, qcomplex_t *cosine);

/**
 * @brief Evaluate complex hyperbolic sine and cosine while sharing their real elementary factors.
 * @param[in] z Complex argument within the native elementary evaluation ranges, passed by value.
 * @param[out] sine Required caller-owned destination, distinct from cosine.
 * @param[out] cosine Required caller-owned destination, distinct from sine.
 * @return No value; scalar outputs follow qc_sinh and qc_cosh, including existing domain and branch conventions.
 * @note Allocates no storage and retains no pointers. Reentrant with separate caller-owned output storage.
 */
void qci_sinh_cosh(qcomplex_t z, qcomplex_t *sine, qcomplex_t *cosine);

#endif
