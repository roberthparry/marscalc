/**
 * @file number_hypergeometric.h
 * @brief Controlled bounded-series entry shared by the hypergeometric coordinator and its native work.
 *
 * Only original real-component views and final finite owners cross this declaration-only boundary.
 * Concrete integer, real, complex and allocator storage remain private to their owning modules.
 * Public callers use num_hypergeometric_pFq() in number-t.h.
 *
 * This interface is private to Number and its own verification clients. Other modules use
 * number-t.h or the controlled Number facades in src/internal/.
 *
 */
#pragma once
#if !defined(MARS_NUMBER_HYPERGEOMETRIC_INTERNAL_ACCESS) && \
    (!defined(__INTELLISENSE__) || !defined(__INCLUDE_LEVEL__) || __INCLUDE_LEVEL__ > 0)
#error "Define MARS_NUMBER_HYPERGEOMETRIC_INTERNAL_ACCESS immediately before this header"
#endif

#include <stdbool.h>
#include <stddef.h>

/** @brief Borrowed real-only component, represented solely by the real module. */
typedef struct _numr_t numr_t;
/** @brief Private finite owner; release accepted results with numf_free(). */
typedef struct _numf_t numf_t;

/**
 * @brief Attempt bounded hypergeometric recurrence without per-term numerical owners.
 * @param sources Borrowed original real/imaginary pairs: upper parameters, lower parameters, argument.
 * @param p Number of upper pairs; p+q+1 readable pairs are a caller-established precondition.
 * @param q Number of lower pairs, with original denominator poles already excluded by the caller.
 * @param nonreal True when imaginary work is needed; false permits only real-coordinate arithmetic.
 * @param real_result True only after original conjugate pairs prove a real result at a real argument.
 * @param precision Requested final significant bits; unsupported budgets decline without changing results.
 * @param[out] result Required fresh two-slot array, assigned independent numf_free() owners only on acceptance.
 * Real work assigns only slot zero. Owners follow the calling workspace and need ordinary capture/escape.
 * @return One after both error endpoints round equally, zero for unsupported sources, host mode, precision,
 * convergence rectangle or ambiguous rounding, minus one with allocation/construction errno on failure.
 * A160-bit fractional grid admits exact integer parameters1..4, real dyadic arguments and precision<=106.
 * A192-bit fractional grid retains wider dyadic real and proved-conjugate coefficient products.
 * The qfloat lane admits original finite coordinates or106-bit recaptures, precision<=53, bounded
 * parameter real parts from-.75 to5, imaginary parts through1, p+q<=4 and argument one-norm<=.500001.
 * Non-zero parameter norms stay away from zero. Its source-capture, component
 * and geometric-tail radii accompany the result. Unsupported host arithmetic retains the wide path.
 * No source/default/host-mode change or address retention occurs; separate immutable calls are reentrant.
 */
int num_hypergeometric_short(const numr_t *sources, size_t p, size_t q, bool nonreal, bool real_result,
                              size_t precision, numf_t **result);

/**
 * @brief Attempt an enclosed recurrence using exact Gaussian rational coefficients and word storage.
 * @param sources Borrowed original upper, lower and argument real/imaginary pairs, readable for p+q+1 pairs.
 * @param p Number of upper parameters; p+q<=4 and p<=q+1 define this bounded entry's supported shape.
 * @param q Number of lower parameters, with original poles already excluded by the coordinator.
 * @param nonreal Whether full Cartesian work is required; real-only sources may omit imaginary output.
 * @param real_result True only for a caller-proved real defining series from original conjugate pairs.
 * @param precision Positive final significant bits, no more than6656, within the finite supported rectangle.
 * @param[out] result Required fresh two-slot owner array, populated only on accepted endpoint rounding.
 * @return One after acceptance, zero for unsupported sources, scale, rectangle or ambiguous rounding,
 * minus one on allocation or arithmetic construction failure with errno set. Accepted owners require
 * numf_free() or ordinary workspace capture. Sources, defaults and host modes are unchanged; no address
 * escapes. Coefficient-prefix, bounded-quotient and term truncation radii, together with a uniform
 * geometric remainder, enclose both components. Dense dyadic confluent coefficients use exact finite
 * differences. The 0F1 lane admits argument one-norm through1.000001 with a separately bounded
 * later term ratio; other shapes retain the half-unit rectangle. Unsupported or ambiguous captures
 * retain the original-source refinement path.
 */
int num_hypergeometric_fixed(const numr_t *sources, size_t p, size_t q, bool nonreal, bool real_result,
                              size_t precision, numf_t **result);
