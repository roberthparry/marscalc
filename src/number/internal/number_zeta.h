/**
 * @file number_zeta.h
 * @brief Declaration-only native zeta work and immutable coefficient generations.
 *
 * Number's coordinator and the Numc zeta family share captured Cartesian work and borrowed mathematical
 * data without exposing finite storage. Persistent numerical results retain two real-only Numr components.
 *
 * This interface is private to Number and its own verification clients. Other modules use
 * number-t.h or the controlled Number facades in src/internal/.
 *
 */
#pragma once
#if !defined(MARS_NUMBER_ZETA_INTERNAL_ACCESS) && \
    (!defined(__INTELLISENSE__) || !defined(__INCLUDE_LEVEL__) || __INCLUDE_LEVEL__ > 0)
#error "Define MARS_NUMBER_ZETA_INTERNAL_ACCESS immediately before including number_zeta.h"
#endif

#include <stdbool.h>
#include <stddef.h>

/** @brief Private native finite owner; public callers use number-t.h instead. */
typedef struct _numf_t numf_t;

/**
 * @brief Read-only captured inputs for one guarded zeta expansion, without exposing concrete storage.
 * Borrowed coordinates remain live and unchanged until the enclosing work call returns. Precision
 * and original-offset rules follow numc_zeta_work_parts(); the descriptor owns nothing.
 */
typedef struct _number_zeta_work_t {
    const numf_t *source[2]; /**< Borrowed real and imaginary source coordinates. */
    const numf_t *offset[2]; /**< Borrowed coordinates of the separately captured original source minus one. */
    size_t working; /**< Guarded significant bits for this expansion. */
    size_t pole_working; /**< Full pole budget, or zero when no separate regular-part budget applies. */
} number_zeta_work_t;

/**
 * @brief Borrow the bounded smallest-factor index shared by zeta powers and logarithm generations.
 * @param[out] count Required destination receiving the number of indexed entries, including zero and one.
 * @return Process-lifetime read-only index, or NULL with EINVAL or a synchronisation error. Entries
 * zero and one contain their indices; primes contain themselves and composites contain a prime divisor.
 * Never modify or release the index. Initialisation is synchronised; immutable calls are reentrant,
 * no caller state is retained and defaults remain unchanged.
 */
const unsigned *numf_zeta_factor_view(size_t *count);

/**
 * @brief Borrow an immutable native logarithm of a positive integer.
 * @param integer Positive bounded summation endpoint, unchanged.
 * @param precision Valid guarded significant bits for the requested generation.
 * @return Process-lifetime borrowed owner at least as precise as requested, or NULL with an allocation
 * or range error. No caller value is retained; immutable generation publication is synchronised.
 */
const numf_t *numf_zeta_logarithm(unsigned integer, size_t precision);

/**
 * @brief Borrow the native Euler--Maclaurin coefficient B_(2k)/(2k)!.
 * @param index Positive bounded coefficient order.
 * @param precision Valid guarded significant bits for the requested generation.
 * @return Process-lifetime borrowed finite owner, or NULL with an allocation or range error. Shared
 * Bernoulli sources and exact native factorials supply the digits; no external numerical engine is used.
 */
const numf_t *numf_zeta_coefficient(unsigned index, size_t precision);

/**
 * @brief Evaluate a positive reciprocal-power sum through the existing normalised Gamma-derivative kernel.
 * @param shift Borrowed captured positive finite point, unchanged and never retained. Its capture uncertainty
 * is at most one relative working ulp; exact points may be evaluated at a wider work budget.
 * @param power Integer exponent from two through UINT_MAX; the sum is over (shift+k)^(-power), k >= 0.
 * @param working Valid guarded significant precision, at least 32; final rounding belongs to the caller.
 * @param[out] error Required destination assigned a conservative absolute error-radius exponent on success.
 * @return Independent working numf_free() owner, or NULL with EINVAL/EDOM/ENOMEM/EOVERFLOW/ERANGE,
 * preserving error. Factorial rescaling is omitted, avoiding large intermediate Gamma values. Work can use
 * the caller's private temporary region; escape an owner before retaining it outside that region. No source,
 * precision default or host-mode changes occur; immutable inputs and separate outputs permit concurrent calls.
 */
numf_t *numf_hurwitz_integer_work(const numf_t *shift, unsigned power, size_t working, __int128 *error);

/**
 * @brief Evaluate a Riemann-zeta value and analytic slope without public intermediate numerical owners.
 * @param source Borrowed captured real and imaginary finite coordinates, unchanged and never retained.
 * @param offset Borrowed independently captured coordinates of the original source minus one. Exact
 * rational endpoint distances must be formed before capture; named coordinates regenerate at working precision.
 * The two arrays may share coordinates. A zero offset is the pole and fails with EDOM.
 * @param working Guarded significant bits from 64 through 32768; the owning family controls final rounding.
 * @param pole_working Zero for ordinary work, or a significant budget from working through32768
 * for a separately evaluated pole on the real axis with |source-1|<2^-16. In that mode, working
 * governs the bounded regular correction and the original offset must be captured at pole_working.
 * The coordinator budgets the correction's absolute error against the larger pole result.
 * @param[out] value Required fresh two-element destination for independent numf_free() Cartesian owners.
 * @param[out] slope Optional distinct fresh destination for the analytic derivative's two finite owners.
 * NULL omits differentiated sums, endpoint terms and coefficient work.
 * @return True after assigning the requested owners, or false with EINVAL/EDOM/ENOMEM/EOVERFLOW/ERANGE,
 * preserving both destinations. Finite half-plane and height limits match the owning public family.
 * Analytic remainder majorants precede experimental guarded agreement; this is not universal rounding
 * certification. No temporary-region address escapes, no input/default changes and immutable calls are reentrant.
 */
bool numc_zeta_work_parts(const numf_t *const source[2], const numf_t *const offset[2], size_t working, size_t pole_working,
                          numf_t *value[2], numf_t *slope[2]);

/**
 * @brief Evaluate positive-real-shift Hurwitz zeta and its analytic exponent derivative together.
 * @param source Borrowed finite Cartesian exponent coordinates, unchanged and never retained.
 * @param offset Borrowed independently captured original exponent-minus-one coordinates. Zero is the pole.
 * @param shift Borrowed strictly positive finite real shift, unchanged and never retained.
 * @param working Guarded significant budget from64 through32768; final rounding belongs to the coordinator.
 * @param[out] value Required fresh two-element destination assigned independent numf_free() owners.
 * @param[out] slope Optional distinct fresh derivative destination with the same ownership. NULL omits
 * differentiated finite sums and Bernoulli recurrences for a value-only evaluation.
 * @return True assigning the requested owners, or false preserving both destinations with EINVAL/EDOM/ENOMEM/
 * EOVERFLOW/ERANGE. Positive real exponents extend through4096; other exponent bounds and analytic tail
 * majorants match numc_zeta_work_parts(). The shifted
 * finite sum shares the same Bernoulli-tail recurrence. No temporary address escapes; independent immutable
 * calls are reentrant, and neither defaults nor the host rounding mode changes. Guarded agreement remains
 * experimental rather than universal correct-rounding certification.
 */
bool numc_hurwitz_work_parts(const numf_t *const source[2], const numf_t *const offset[2], const numf_t *shift,
                             size_t working, numf_t *value[2], numf_t *slope[2]);

/**
 * @brief Evaluate two guarded positive-shift Hurwitz expansions, sharing identical-point lattice powers.
 * @param inputs Borrowed two-element captured exponent view, with the wider working budget second;
 * original-offset rules match numc_hurwitz_work_parts(). No source or offset is retained or changed.
 * @param shifts Borrowed two-element array of strictly positive finite real shifts, unchanged.
 * @param[out] values Required fresh two-by-two destination for numf_free() owners by expansion and coordinate.
 * @param[out] slopes Optional distinct fresh two-by-two destination for derivative owners; NULL omits slopes.
 * @return True after assigning every requested owner, or false preserving destinations with the errors of
 * numc_hurwitz_work_parts(). For integer and half-integer shifts, identical exponent captures may borrow
 * the wider expansion's transient powers. Separate sums, endpoints, tails and final roundings remain;
 * unequal exponent captures share nothing. Other shifts retain the ordinary recurrence. No result is
 * memoised, temporary addresses do not escape, and immutable independent calls are reentrant.
 */
bool numc_hurwitz_work_pair(const number_zeta_work_t inputs[2], const numf_t *const shifts[2],
                             numf_t *values[2][2], numf_t *slopes[2][2]);

/**
 * @brief Evaluate a principal Hurwitz value and optional analytic slope at a finite complex shift.
 * @param source Borrowed finite real and imaginary exponent coordinates, unchanged and never retained.
 * @param offset Borrowed separately captured original exponent-minus-one coordinates; zero is the pole.
 * @param shift Borrowed finite real and imaginary shift coordinates, away from non-positive integer poles.
 * @param working Guarded significant budget from64 through32768; final rounding belongs to the caller.
 * @param[out] value Required fresh pair assigned independent numf_free() work owners on success.
 * @param[out] slope Optional distinct fresh pair for the exponent derivative; NULL omits differentiated work.
 * @return True after assigning requested owners, or false preserving destinations with EINVAL/EDOM/ERANGE
 * or allocation errors. Absolute exponent coordinates are bounded by4096 and1024 respectively; shift
 * coordinates are bounded by4096. Finite powers use the principal logarithm. An angular Bernoulli-tail
 * majorant precedes the coordinator's wider agreement; this is not universal rounding certification.
 * Work follows the active temporary region and must escape before its expiry. Inputs, defaults and host
 * rounding are unchanged; immutable independent calls are reentrant.
 */
bool numc_hurwitz_complex_work_parts(const numf_t *const source[2], const numf_t *const offset[2],
                                      const numf_t *const shift[2], size_t working,
                                      numf_t *value[2], numf_t *slope[2]);

/**
 * @brief Evaluate two guarded expansions, sharing transient powers only for identical captured finite points.
 * @param inputs Borrowed two-element input view, with the wider working budget second; never retained or modified.
 * @param[out] values Required fresh two-by-two destination for independent numf_free() owners by expansion/coordinate.
 * @param[out] slopes Optional distinct fresh two-by-two derivative destination with the same ownership;
 * NULL omits differentiated sums, endpoint terms and Bernoulli recurrences.
 * @return True assigning all requested persistent owners, or false with the errors of numc_zeta_work_parts(),
 * preserving destinations. The wider expansion runs first; the lower expansion can borrow its Dirichlet
 * powers when both captured coordinates agree exactly, including real inputs. Sums, endpoint terms,
 * Bernoulli tails and working roundings remain separate. Unequal captures do not share powers.
 * No result is memoised across calls, no transient address escapes, defaults and host mode stay unchanged,
 * and immutable independent calls are reentrant. The owning coordinator still checks final agreement.
 */
bool numc_zeta_work_pair(const number_zeta_work_t inputs[2], numf_t *values[2][2], numf_t *slopes[2][2]);
