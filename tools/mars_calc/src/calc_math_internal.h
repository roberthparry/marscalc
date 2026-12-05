/**
 * @file calc_math_internal.h
 * @brief Private calculator compositions and numeric argument adapters.
 *
 * The generated calculator catalogue uses these adapters where number_t arguments require validation
 * before calling an integer-parameter native API, or where parameter sequences are passed as scalar
 * calculator arguments. All inputs are borrowed and all successful results are independently owned.
 * The forward Lambert map composes existing native arithmetic at the selected working precision.
 */
#if !defined(MARS_CALC_INTERNAL_ACCESS) && \
    (!defined(__INTELLISENSE__) || !defined(__INCLUDE_LEVEL__) || __INCLUDE_LEVEL__ > 0)
#error "Define MARS_CALC_INTERNAL_ACCESS immediately before including calc_math_internal.h"
#endif
#ifndef MARS_CALC_MATH_INTERNAL_H
#define MARS_CALC_MATH_INTERNAL_H

#include "number-t.h"

/**
 * @brief Evaluate the forward Lambert map x exp(x) using native numerical operations.
 * @param x Borrowed real or complex input; the value is unchanged.
 * @return Owned product, released with num_destroy(), or NUM_NAN on invalid input or native failure.
 * @note Native multiplication and exponential precision, domain and work limits apply. No text parsing or
 * conversion to machine precision occurs. The principal inverse is lambert_w0; lambert_wm1 supplies the lower real branch.
 */
number_t calc_xexp(number_t x);

/**
 * @brief Find the standard normal z-score whose cumulative probability is p.
 * @param p Borrowed finite real probability in [0, 1]; the value is unchanged.
 * @return Owned z-score, released with num_destroy(); negative/positive infinity at zero/one, or NUM_NAN for
 * an invalid probability or native failure. Calculator transactions reject non-finite answers with their usual error.
 * @note Mean is zero and standard deviation one. Uses the smaller tail and native inverse erfc at the larger
 * of input and selected precision, avoiding cancellation near zero or one. No machine-precision conversion occurs.
 */
number_t calc_normal_inv(number_t p);

/**
 * @brief Divide a numerical value by one hundred.
 * @param x Borrowed numerical argument.
 * @return Owned result released with num_destroy(), or NUM_NAN for invalid input or native failure.
 * @note Integer adapter inputs are checked exactly before conversion and restricted to bounded work.
 */
number_t calc_percent(number_t x);

/**
 * @brief Return the number of significant integer bits.
 * @param x Borrowed numerical argument.
 * @return Owned result released with num_destroy(), or NUM_NAN for invalid input or native failure.
 * @note Integer adapter inputs are checked exactly before conversion and restricted to bounded work.
 */
number_t calc_bit_length(number_t x);

/**
 * @brief Evaluate clausen with validated native integer parameters.
 * @param x Borrowed first argument. @param y Borrowed second argument.
 * @return Owned result released with num_destroy(), or NUM_NAN for invalid input or native failure.
 * @note Integer adapter inputs are checked exactly before conversion and restricted to bounded work.
 */
number_t calc_clausen(number_t x, number_t y);

/**
 * @brief Evaluate clear_bit with validated native integer parameters.
 * @param x Borrowed first argument. @param y Borrowed second argument.
 * @return Owned result released with num_destroy(), or NUM_NAN for invalid input or native failure.
 * @note Integer adapter inputs are checked exactly before conversion and restricted to bounded work.
 */
number_t calc_clear_bit(number_t x, number_t y);

/**
 * @brief Evaluate exact integer factorials or their Gamma continuation at the working precision.
 * @param x Borrowed finite real or complex argument; never modified.
 * @return Owned result released with num_destroy(), or NUM_NAN at a pole, for invalid input or native failure.
 * @note Non-negative real integers through 1000000 use num_factorial(); larger integers remain outside the
 * calculator work limit. Other finite arguments use Gamma(x + 1), including negative non-integers and complex values.
 * Negative integers are poles. The caller selects the numerical working precision before invoking this adapter.
 */
number_t calc_factorial(number_t x);

/**
 * @brief Evaluate Fibonacci after validating a non-negative bounded integer.
 * @param x Borrowed numerical argument.
 * @return Owned result released with num_destroy(), or NUM_NAN for invalid input or native failure.
 * @note Integer adapter inputs are checked exactly before conversion and restricted to bounded work.
 */
number_t calc_fibonacci(number_t x);

/**
 * @brief Evaluate pFq from p, q, z and the upper/lower parameter sequences.
 * @param arguments Borrowed array of count numbers. @param count Number of scalar arguments.
 * @return Owned result released with num_destroy(), or NUM_NAN for invalid input or native failure.
 * @note Integer adapter inputs are checked exactly before conversion and restricted to bounded work.
 */
number_t calc_hypergeometric(const number_t *arguments, unsigned count);

/**
 * @brief Return one for a prime integer and zero otherwise.
 * @param x Borrowed numerical argument.
 * @return Owned result released with num_destroy(), or NUM_NAN for invalid input or native failure.
 * @note Integer adapter inputs are checked exactly before conversion and restricted to bounded work.
 */
number_t calc_is_prime(number_t x);

/**
 * @brief Evaluate Lauricella F from a, c and paired upper-parameter/coordinate values.
 * @param arguments Borrowed array of count numbers. @param count Number of scalar arguments.
 * @return Owned result released with num_destroy(), or NUM_NAN for invalid input or native failure.
 * @note Integer adapter inputs are checked exactly before conversion and restricted to bounded work.
 */
number_t calc_lauricella(const number_t *arguments, unsigned count);

/**
 * @brief Evaluate ldexp with validated native integer parameters.
 * @param x Borrowed first argument. @param y Borrowed second argument.
 * @return Owned result released with num_destroy(), or NUM_NAN for invalid input or native failure.
 * @note Integer adapter inputs are checked exactly before conversion and restricted to bounded work.
 */
number_t calc_ldexp(number_t x, number_t y);

/**
 * @brief Evaluate mul_pow10 with validated native integer parameters.
 * @param x Borrowed first argument. @param y Borrowed second argument.
 * @return Owned result released with num_destroy(), or NUM_NAN for invalid input or native failure.
 * @note Integer adapter inputs are checked exactly before conversion and restricted to bounded work.
 */
number_t calc_mul_pow10(number_t x, number_t y);

/**
 * @brief Evaluate polygamma with validated native integer parameters.
 * @param x Borrowed first argument. @param y Borrowed second argument.
 * @return Owned result released with num_destroy(), or NUM_NAN for invalid input or native failure.
 * @note Integer adapter inputs are checked exactly before conversion and restricted to bounded work.
 */
number_t calc_polygamma(number_t x, number_t y);

/**
 * @brief Evaluate ten raised to a real or complex exponent at the selected working precision.
 * @param x Borrowed finite exponent, restricted to magnitude at most one million to bound work.
 * @return Owned result released with num_destroy(), or NUM_NAN for invalid input or native failure.
 * @note Bounded integer exponents retain the native decimal-scaling fast path. Other exponents use num_pow().
 */
number_t calc_pow10(number_t x);

/**
 * @brief Evaluate roundn with validated native integer parameters.
 * @param x Borrowed first argument. @param y Borrowed second argument.
 * @return Owned result released with num_destroy(), or NUM_NAN for invalid input or native failure.
 * @note Integer adapter inputs are checked exactly before conversion and restricted to bounded work.
 */
number_t calc_roundn(number_t x, number_t y);

/**
 * @brief Evaluate rounds with validated native integer parameters.
 * @param x Borrowed first argument. @param y Borrowed second argument.
 * @return Owned result released with num_destroy(), or NUM_NAN for invalid input or native failure.
 * @note Integer adapter inputs are checked exactly before conversion and restricted to bounded work.
 */
number_t calc_rounds(number_t x, number_t y);

/**
 * @brief Evaluate set_bit with validated native integer parameters.
 * @param x Borrowed first argument. @param y Borrowed second argument.
 * @return Owned result released with num_destroy(), or NUM_NAN for invalid input or native failure.
 * @note Integer adapter inputs are checked exactly before conversion and restricted to bounded work.
 */
number_t calc_set_bit(number_t x, number_t y);

/**
 * @brief Evaluate shl with validated native integer parameters.
 * @param x Borrowed first argument. @param y Borrowed second argument.
 * @return Owned result released with num_destroy(), or NUM_NAN for invalid input or native failure.
 * @note Integer adapter inputs are checked exactly before conversion and restricted to bounded work.
 */
number_t calc_shl(number_t x, number_t y);

/**
 * @brief Evaluate shr with validated native integer parameters.
 * @param x Borrowed first argument. @param y Borrowed second argument.
 * @return Owned result released with num_destroy(), or NUM_NAN for invalid input or native failure.
 * @note Integer adapter inputs are checked exactly before conversion and restricted to bounded work.
 */
number_t calc_shr(number_t x, number_t y);

/**
 * @brief Evaluate test_bit with validated native integer parameters.
 * @param x Borrowed first argument. @param y Borrowed second argument.
 * @return Owned result released with num_destroy(), or NUM_NAN for invalid input or native failure.
 * @note Integer adapter inputs are checked exactly before conversion and restricted to bounded work.
 */
number_t calc_test_bit(number_t x, number_t y);

#endif
