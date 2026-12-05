/**
 * @file number_internal.h
 * @brief Controlled cross-module numeric interface.
 *
 * Declares selected representation queries, precision conversions and scoped numeric support needed by native MARS
 * modules. Callers should prefer number_t and use this guarded interface only where the public API is
 * insufficient. Define MARS_SHARED_NUMBER_INTERNAL_ACCESS immediately before inclusion. Numeric inputs are
 * borrowed unless explicitly stated otherwise: passing a number_t by value does not transfer its storage.
 * Release owned numeric results and successfully populated numeric outputs with num_destroy. Scope tokens
 * remain owned by the scope mechanism and must never be destroyed by consumers of this interface.
 *
 * This header is an implementation detail under src/, not an installed public API. Keep its consumers within the
 * documented module boundary and preserve any explicit internal-access guards.
 */

#ifndef NUMBER_SHARED_INTERNAL_H
#define NUMBER_SHARED_INTERNAL_H

#if !defined(MARS_SHARED_NUMBER_INTERNAL_ACCESS) && \
    (!defined(__INTELLISENSE__) || !defined(__INCLUDE_LEVEL__) || __INCLUDE_LEVEL__ > 0)
#error "Private header requires MARS_SHARED_NUMBER_INTERNAL_ACCESS."
#endif

#include "number-t.h"

/**
 * @brief Return an owned temporary from a nested numerical scope to its caller's scope.
 * @param scope Required address of the active innermost scope; left and cleared before returning.
 * @param result Live result owned by that scope; preserved while its other temporaries are released.
 * @return The live result, registered with the caller's scope when one exists, otherwise explicitly owned.
 * Release with num_destroy() or allow the caller's scope to reclaim it. The calling thread owns both scopes.
 */
number_t number_scope_result(num_scope_t **scope, number_t result);

/**
 * @brief Apply native operator display metadata to a returned numeric handle.
 * @param value Live return value whose ownership is retained by the returned handle.
 * @param display Exact or floating category; inherit and dependent leave the existing policy intact.
 * @return The same live value; no allocation, payload mutation or extra ownership occurs. Release once with num_destroy().
 * Intended for expression evaluation and constant folding, which must preserve the native operation's
 * presentation category even when algebra reduces its result to an exact integer constant.
 */
number_t number_with_display(number_t value, num_display_t display);

/** @brief Native arithmetic result-display matrix, indexed by exact/floating categories in that order. */
extern const num_display_t number_arithmetic_display[2][2];

/**
 * @brief Resolve a binary operator's advertised result category by direct two-by-two table lookup.
 * @param a Borrowed left operand. @param b Borrowed right operand.
 * @param matrix Borrowed exact/floating policy matrix, or NULL to retain the native result category.
 * @return The selected category, or NUM_DISPLAY_INHERIT for a NULL matrix or invalid operands.
 * Does not allocate, change storage or transfer ownership. Intended for native expression dispatch.
 */
num_display_t number_binary_display(number_t a, number_t b, const num_display_t matrix[2][2]);

/**
 * @brief Evaluate the second zeta derivative for formal expression calculus at the operand's precision.
 * @param[in] x Borrowed finite scalar away from the pole at one; unchanged.
 * @return Owned guarded finite-difference result, released with num_destroy(), or NaN on invalid input,
 * stopped work or unresolved forward evaluation. Does not change global precision; supports at most 32768 bits.
 * @note This controlled helper supports numerical evaluation of a first derivative of zetap; higher orders
 * remain formal. Both forward evaluations use extended precision before the final rounding.
 */
number_t number_zeta_second_derivative(number_t x);

/**
 * @brief Evaluate the private weighted polylogarithmic Lambert kernel used by q-function calculus.
 * @param a Borrowed polylogarithm multiplier.
 * @param q Borrowed non-zero base, with principal powers.
 * @param z Borrowed initial coordinate.
 * @param weight Non-negative integer polynomial weight, at most 64.
 * @param order Integer polylogarithm order in [-32,32].
 * @param count Number of terms, at most 100000, or SIZE_MAX for the infinite section.
 * @return Owned sum of (n+z)^weight Li_order(a q^(n+z)), starting at n=0; release with num_destroy().
 * Infinite sections require |q|<1. Invalid input, poles, exhausted work and non-convergence
 * return NaN. This private kernel also implements the explicitly defined public num_lambert_S() convention.
 * Inputs are unchanged; local scratch and temporary precision follow the calling thread.
 */
number_t number_lambert_series(number_t a, number_t q, number_t z, unsigned weight, long order, size_t count);

/**
 * @brief Evaluate analytic mixed q-base and argument partials of q-digamma without finite differences.
 * @param q Borrowed base; real q>1 uses reciprocal-base continuation.
 * @param z Borrowed argument on the principal branch, away from poles.
 * @param q_order Ordinary derivative order in q, at most 16.
 * @param z_order Ordinary derivative order in z, at most 16.
 * @return Owned partial derivative, released with num_destroy(), or NaN outside supported convergence
 * domains, at poles or on exhaustion of the current computation control. At q=1, real-base extension
 * derivatives use exact Bernoulli jets; isolated points elsewhere on the unit circle remain undefined.
 * Scratch state is call-local and inputs are unchanged.
 */
number_t number_qdigamma_partial(number_t q, number_t z, unsigned q_order, unsigned z_order);

/** @brief Symbolic identities carried by number's shared mathematical and physical constants. */
typedef enum number_const_id_t {
    NUMBER_CONST_ZERO,
    NUMBER_CONST_ONE,
    NUMBER_CONST_NEG_ONE,
    NUMBER_CONST_HALF,
    NUMBER_CONST_ONE_AND_HALF,
    NUMBER_CONST_ONE_THIRD,
    NUMBER_CONST_QUARTER,
    NUMBER_CONST_ONE_SIXTH,
    NUMBER_CONST_ONE_EIGHTH,
    NUMBER_CONST_ONE_TENTH,
    NUMBER_CONST_TWO,
    NUMBER_CONST_TEN,
    NUMBER_CONST_PI,
    NUMBER_CONST_2PI,
    NUMBER_CONST_PI_2,
    NUMBER_CONST_NEG_PI_2,
    NUMBER_CONST_PI_4,
    NUMBER_CONST_3PI_4,
    NUMBER_CONST_PI_6,
    NUMBER_CONST_PI_3,
    NUMBER_CONST_2_PI,
    NUMBER_CONST_E,
    NUMBER_CONST_INV_E,
    NUMBER_CONST_NEG_INV_E,
    NUMBER_CONST_LN2,
    NUMBER_CONST_LN10,
    NUMBER_CONST_INVLN2,
    NUMBER_CONST_EULER_MASCHERONI,
    NUMBER_CONST_PHI,
    NUMBER_CONST_SQRT_HALF,
    NUMBER_CONST_SQRT2,
    NUMBER_CONST_SQRT3,
    NUMBER_CONST_SQRT2_OVER_TWO,
    NUMBER_CONST_SQRT3_OVER_TWO,
    NUMBER_CONST_SQRT_2PI,
    NUMBER_CONST_SQRT_PI,
    NUMBER_CONST_SQRT_PI_OVER_TWO,
    NUMBER_CONST_SQRT1ONPI,
    NUMBER_CONST_2_SQRTPI,
    NUMBER_CONST_NEG_TWO_OVER_SQRT_PI,
    NUMBER_CONST_INV_SQRT_2PI,
    NUMBER_CONST_LOG_SQRT_2PI,
    NUMBER_CONST_LN_2PI,
    NUMBER_CONST_PI_SQUARED,
    NUMBER_CONST_2PI_CUBED,
    NUMBER_CONST_NAN,
    NUMBER_CONST_INF,
    NUMBER_CONST_NINF,
    NUMBER_CONST_I,
    NUMBER_CONST_NEG_I,
    NUMBER_CONST_SPEED_OF_LIGHT,
    NUMBER_CONST_ELEMENTARY_CHARGE,
    NUMBER_CONST_PLANCK,
    NUMBER_CONST_BOLTZMANN,
    NUMBER_CONST_AVOGADRO,
    NUMBER_CONST_STANDARD_GRAVITY,
    NUMBER_CONST_ASTRONOMICAL_UNIT,
    NUMBER_CONST_JULIAN_YEAR,
    NUMBER_CONST_CATALAN, /**< Catalan constant G, correctly rounded by MPFR. */
    NUMBER_CONST_APERY, /**< Apéry constant ζ(3), correctly rounded by MPFR. */
    NUMBER_CONST_COUNT
} number_const_id_t;

/**
 * @brief Read a constant's retained symbolic identity without numeric comparison or materialisation.
 * @param number Borrowed value; no ownership or lifetime changes occur.
 * @param id_out Receives its identity, or NUMBER_CONST_COUNT when no identity is retained.
 * @return True when a symbolic identity is available; false for invalid or untagged values.
 * @note The historical function name also covers materialised constants that retain their identity.
 */
bool number_const_id_from_immortal(const number_t *number, number_const_id_t *id_out);

/**
 * @brief Recognise exact special-angle sine and cosine from a real number's intrinsic constant identity.
 * @param angle Borrowed angle in radians; ordinary numerical approximations are never inferred to be π.
 * @param[out] sine Optional result destination, distinct from cosine; release with num_destroy().
 * @param[out] cosine Optional result destination; release with num_destroy().
 * @return True for exact zero or a supported rational multiple of π, otherwise false without changing outputs.
 * No input ownership transfers. This controlled interface lets symbolic consumers share native arithmetic rules.
 */
bool number_sincos_identity(number_t angle, number_t *sine, number_t *cosine);

/**
 * @brief Return the native invalid-value sentinel; no numeric storage is allocated.
 * @return Native invalid-value sentinel with no allocated numeric storage.
 */
number_t number_invalid(void);

/**
 * @brief Report whether the borrowed number uses shared immortal storage.
 * @param number Borrowed numeric input; passing it by value does not transfer its storage.
 * @return True when the documented structural property holds; false otherwise.
 */
bool num_is_immortal(number_t number);

/**
 * @brief Report whether the borrowed number uses the arbitrary-precision real backend.
 * @param number Borrowed numeric input; passing it by value does not transfer its storage.
 * @return True when the documented structural property holds; false otherwise.
 */
bool num_is_inexact_real_backend(number_t number);

/**
 * @brief Report whether the borrowed number uses the arbitrary-precision complex backend.
 * @param number Borrowed numeric input; passing it by value does not transfer its storage.
 * @return True when the documented structural property holds; false otherwise.
 */
bool num_is_complex_backend(number_t number);

/**
 * @brief Read exact real numerator and denominator into caller-owned long outputs when representable.
 * @param number Borrowed numeric input; passing it by value does not transfer its storage.
 * @param numerator Required caller-owned output receiving the exact signed-long numerator on success.
 * @param denominator Required caller-owned output receiving the exact signed-long denominator on success.
 * @return True when the requested operation succeeds; false when unavailable, invalid or unsuccessful.
 */
bool num_get_small_rational(number_t number, long *numerator, long *denominator);

/**
 * @brief Split an exact fraction n/d whose reduced denominator is a non-unit integer square.
 * @param number Borrowed exact rational; inexact and non-rational values are rejected.
 * @param numerator Initialised owned output, replaced with the exact numerator on success.
 * @param denominator_root Distinct initialised owned output, replaced with the positive integer square root of d.
 * @return True on an exact match; false leaves outputs unchanged. Release successful outputs with num_destroy.
 */
bool num_extract_square_denominator(number_t number, number_t *numerator, number_t *denominator_root);

/**
 * @brief Convert a borrowed value to an owned real at the requested precision; release with num_destroy.
 * @param number Borrowed numeric input; passing it by value does not transfer its storage.
 * @param precision_bits Requested numeric precision in bits; zero retains the conversion's default precision.
 * @return Owned numeric result released with num_destroy; the native invalid-value sentinel indicates failure.
 */
number_t num_as_inexact_real_prec(number_t number, size_t precision_bits);

/**
 * @brief Convert a borrowed value to an owned complex at the requested precision; release with num_destroy.
 * @param number Borrowed numeric input; passing it by value does not transfer its storage.
 * @param precision_bits Requested numeric precision in bits; zero retains the conversion's default precision.
 * @return Owned numeric result released with num_destroy; the native invalid-value sentinel indicates failure.
 */
number_t num_as_complex_prec(number_t number, size_t precision_bits);

/**
 * @brief Suspend scoped numeric allocation; pair each call with number_scope_resume on the same thread.
 * @return Borrowed scope token paired with number_scope_resume on the same thread; never free the token.
 */
num_scope_t *number_scope_suspend(void);

/**
 * @brief Resume a suspended numeric allocation scope without freeing the borrowed scope token.
 * @param scope Borrowed scope token returned by number_scope_suspend; the scope remains caller-owned.
 */
void number_scope_resume(num_scope_t *scope);

/**
 * @brief Restore a suspended scope from a compiler cleanup callback; never destroys the scope.
 * @param scope Caller-owned address of a borrowed scope token; the pointed-to scope is never freed here.
 */
void num_scope_resume_cleanup(num_scope_t **scope);

/**
 * @brief Evaluate the argument derivative of the Lommel function; release the owned result with num_destroy.
 * @param mu Mathematical order parameter of the Lommel function, passed by value without transferring storage.
 * @param nu Mathematical order parameter of the Lommel function, passed by value without transferring storage.
 * @param argument Borrowed numeric argument of the Lommel function; its storage remains caller-owned.
 * @return Owned numeric result released with num_destroy; the native invalid-value sentinel indicates failure.
 */
number_t num_lommel_S_derivative_internal(const number_t mu, const number_t nu, const number_t argument);

/**
 * @brief Bounded Appell series plan shared with commuting-matrix functional calculus.
 * @details The fields contain values only and own no storage; no release is required.
 */
typedef struct _number_appell_plan_t {
    unsigned degree; /**< Last total degree, including the independently bounded polynomial/geometric tail. */
    size_t working_bits; /**< Guarded arithmetic precision; never more than the scalar kernel's 32768-bit budget. */
    long m_last; /**< Last first-axis degree for a terminating numerator or zero variable; LONG_MAX otherwise. */
    long n_last; /**< Last second-axis degree for a terminating numerator or zero variable; LONG_MAX otherwise. */
} number_appell_plan_t;

/**
 * @brief Plan the absolutely convergent joint-matrix series without evaluating a scalar Appell result.
 * @param family Appell family index, one through four.
 * @param[in] parameters Borrowed array of four parameters for F1/F4 or five for F2/F3, in public API order.
 * @param x_radius Finite non-negative first matrix norm, passed by value without ownership transfer.
 * @param y_radius Finite non-negative second matrix norm, passed by value without ownership transfer.
 * @param precision Required output precision in bits, below the scalar working budget.
 * @param[out] plan Caller-owned destination, valid only when the function returns true.
 * @return True when a polynomial or geometric tail proves a sufficient bounded degree; false for invalid
 * parameters, denominator poles, unsupported norms, convergence regions or numerical budgets. No arguments
 * are consumed. Temporary storage is local; independent calls are thread-safe.
 */
bool number_appell_series_plan(unsigned family, const number_t *parameters, number_t x_radius,
                                number_t y_radius, size_t precision, number_appell_plan_t *plan);


/** @brief Suspend numeric scope allocation until lexical-scope cleanup resumes it automatically. */
#define NUM_SCOPE_SUSPEND(name)                                                                                        \
    __attribute__((cleanup(num_scope_resume_cleanup))) num_scope_t *(name) = number_scope_suspend()

#endif
