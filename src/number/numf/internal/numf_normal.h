/**
 * @file numf_normal.h
 * @brief Module-private native Gaussian kernels with independent finite work owners.
 *
 * Only the Numf implementation consumes these declarations. Number coordinators and independent
 * tests use the declaration-only number_math.h facade. Concrete finite storage remains
 * opaque; kernels return independent work owners and leave final publication to the calling module.
 */
#pragma once
#if !defined(MARS_NUMF_NORMAL_INTERNAL_ACCESS) && \
    (!defined(__INTELLISENSE__) || !defined(__INCLUDE_LEVEL__) || __INCLUDE_LEVEL__ > 0)
#error "Define MARS_NUMF_NORMAL_INTERNAL_ACCESS immediately before this header"
#endif

#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>

/** @brief Opaque finite owner; ordinary independent results use numf_free(). */
typedef struct _numf_t numf_t;

/**
 * @brief Evaluate a direct cumulative integral on the shared exact 124-bit polynomial grid.
 * @param source Borrowed ordinary finite dyadic of at most 106 source bits and magnitude at most one.
 * Unsupported sources are declined unchanged; no source or coefficient storage is retained.
 * @param precision Valid requested significant budget through 106 bits.
 * @param[out] result Required fresh destination assigned an independent numf_free() owner on acceptance.
 * @return One for common interval rounding, zero for unsupported or ambiguous work, minus one
 * with EINVAL/ENOMEM/EOVERFLOW. The complete source is imported before halving its squared grid;
 * defaults and host mode are unchanged. Workspace escape/publication remains the caller's duty.
 * Immutable calls with independently owned destinations are reentrant.
 */
int numf_normal_cdf_pair(const numf_t *source, size_t precision, numf_t **result);

/**
 * @brief Evaluate a bounded cumulative kernel after its owner has established native eligibility.
 * @param input Exact finite binary64 source, borrowed by value.
 * @param precision Valid final significant budget from 1 through 53, already checked by the owner.
 * @param[out] result Required fresh destination assigned a numf_free() owner only on acceptance.
 * @return One for a common rounding enclosure, zero for unsupported/ambiguous work, minus one on
 * allocation failure. No source/default mutation, host-mode change or retained storage occurs;
 * independent calls are reentrant. Only the owner calls this kernel with established metadata.
 */
int numf_normal_cdf_point(double input, size_t precision, numf_t **result);

/**
 * @brief Attempt an enclosed Gaussian density for one exact binary64 source.
 * @param input Finite exact source passed by value; only magnitude at most eight is admitted.
 * @param precision Requested significant budget; only53 bits are admitted.
 * @param[out] result Required fresh destination assigned a numf_free() owner only on acceptance.
 * @return One for common rounding of the bounded polynomial enclosure, zero outside the native
 * nearest-rounding64-bit long-double profile or for ambiguous work, minus one on allocation failure.
 * Inputs, defaults and host mode stay unchanged; no storage is retained and calls are reentrant.
 */
int numf_normal_pdf_point(double input, size_t precision, numf_t **result);

/**
 * @brief Attempt an allocation-free correctly rounded binary64 Gaussian density.
 * @param input Exact finite source passed by value; magnitude at most eight is admitted.
 * @param[out] result Required destination assigned the common rounding of the numerical enclosure.
 * @return True on acceptance, false preserving result outside the64-bit long-double nearest-rounding
 * profile or when the enclosure is ambiguous. No input, default or host-mode changes occur; results
 * have no separate lifetime, and independent destinations permit reentrant calls.
 */
bool numf_normal_pdf_native_value(double input, double *result);

/**
 * @brief Attempt an allocation-free correctly rounded binary64 Gaussian cumulative value.
 * @param input Exact finite binary64 source, passed by value and never retained.
 * @param[out] result Required destination assigned only after common rounding of the original-source enclosure.
 * @return True on acceptance, false for unsupported source ranges, host profiles or ambiguous rounding.
 * Native integral polynomials and positive/negative tail bounds share their ordinary work kernels.
 * No allocation, source/default mutation or host-mode change occurs. Independent calls are reentrant.
 */
bool numf_normal_cdf_native_value(double input, double *result);

/**
 * @brief Round a bounded one-word Gaussian log density without constructing a floating owner.
 * @param source Exact non-zero magnitude of the dyadic input, unchanged and never retained.
 * @param scale Binary input scale; only values from minus60 through three with magnitude below eight are admitted.
 * @param precision Requested significant budget from one through53 bits.
 * @param[out] word Required destination for the accepted canonical odd result magnitude.
 * @param[out] result_scale Required distinct destination for the result's signed binary scale.
 * @return One after integer-grid enclosure rounding, zero for unsupported or ambiguous input,
 * minus one with constant-cache allocation failure. Outputs change only on acceptance and require
 * no release. Source sign is irrelevant because the log density is even; the result is negative.
 * No defaults or floating-environment changes occur. Independent destinations permit reentrant calls.
 */
int numf_normal_logpdf_word(uint64_t source, int64_t scale, size_t precision,
                             uint64_t *word, int64_t *result_scale);

/**
 * @brief Share the native inverse family's reduced exponential polynomial with another Numf kernel.
 * @param argument Reduced finite value with absolute magnitude at most .36, already checked by the caller.
 * @param exponent Checked binary scaling power within the normal long-double range.
 * @return Approximation to exp(argument)*2^exponent, without ownership or allocation. The enclosing
 * kernel supplies its complete source/evaluation error budget; no final-rounding claim is made here.
 * Defaults and host mode remain unchanged and independent calls are reentrant.
 */
long double numf_exponential_native_reduced(long double argument, long exponent);

/**
 * @brief Attempt an enclosed short-precision real Gaussian cumulative tail.
 * @param source Borrowed ordinary finite source, unchanged; unsupported regions are declined.
 * @param precision Valid requested significant budget through 106 bits.
 * @param[out] result Required fresh slot assigned an independent numf_free() owner only on acceptance.
 * @return One for common endpoint rounding, zero for unsupported/ambiguous work, minus one with
 * allocation/range failure. A native generated Mills-ratio row and independently enclosed Gaussian density
 * form the probability before its sole final rounding. No workspace storage, input or default changes;
 * immutable calls with independent destinations are reentrant.
 */
int numf_normal_cdf_tail(const numf_t *source, size_t precision, numf_t **result);
