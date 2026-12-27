/**
 * @file number_lambert_sum.h
 * @brief Declaration-only exact moments and rational kernels shared by Lambert-sum evaluation and tests.
 *
 * The owning Lambert controller and focused ordinary tests share exact algebra before any floating
 * capture. Integer power sums avoid traversing a long finite section, and non-positive polylogarithm
 * orders reuse the Lerch generating polynomials. Numerical source controllers and concrete storage
 * remain private. Ordinary callers use number-t.h.
 *
 * This interface is private to Number and its own verification clients. Other modules use
 * number-t.h or the controlled Number facades in src/internal/.
 *
 */
#pragma once
#if !defined(MARS_NUMBER_LAMBERT_SUM_INTERNAL_ACCESS) && \
    (!defined(__INTELLISENSE__) || !defined(__INCLUDE_LEVEL__) || __INCLUDE_LEVEL__ > 0)
#error "Define MARS_NUMBER_LAMBERT_SUM_INTERNAL_ACCESS immediately before this controlled interface"
#endif

#include <stdbool.h>
#include <stddef.h>

#include "number-t.h"

/**
 * @brief Evaluate the weighted polylogarithmic Lambert kernel used by Number's q-function calculus.
 * @param a Borrowed polylogarithm multiplier.
 * @param q Borrowed non-zero base, with principal powers.
 * @param z Borrowed initial coordinate.
 * @param weight Non-negative integer polynomial weight, at most 64.
 * @param order Integer polylogarithm order in [-32,32].
 * @param count Number of terms, at most 100000, or SIZE_MAX for the infinite section.
 * @return Owned sum of (n+z)^weight Li_order(a q^(n+z)), starting at n=0; release with num_destroy().
 * Unsupported integer bounds return an invalid handle with EDOM. Other domain and failure conventions
 * follow num_lambert_S(); infinite sections require |q|<1. Inputs are unchanged, and local scratch and
 * temporary precision follow the calling thread.
 */
number_t number_lambert_series(number_t a, number_t q, number_t z, unsigned weight, long order, size_t count);

/** @brief Opaque native finite work owner; independent returned values require numf_free(). */
typedef struct _numf_t numf_t;

/** @brief Borrowed real source; storage remains private to the real-value module. */
typedef struct _numr_t numr_t;

/** @brief Opaque Cartesian owner; release independent returned values with numc_free(). */
typedef struct _numc_t numc_t;

/**
 * @brief Construct the exact positive Eulerian row used by private rational polylogarithms.
 * @param degree Valid degree through32, already checked by the caller; degree zero supplies one.
 * @param[out] row Required32-slot destination; every slot is initialised, and coefficients fit unsigned128.
 * Immutable exact rows initialise once with synchronised publication; subsequent calls only copy
 * coefficient data. No numerical result is cached, no allocation or finite rounding occurs, and
 * disjoint destinations permit reentrant calls.
 */
void num_lambert_coefficients(unsigned degree, unsigned __int128 row[32]);

/**
 * @brief Try enclosed short real Lambert work on the native qfloat grid.
 * @param sources Three borrowed finite original real sources for a,q,z, unchanged and never retained.
 * @param weight Valid polynomial degree through64.
 * @param order Valid integer polylogarithm order in[-32,32]. Positive orders use an enclosed disk series.
 * @param count Valid finite count through100000 or SIZE_MAX for a contracting infinite section.
 * @param coordinate Original integral z in[0,32], or INT_MIN when not proved integral.
 * @param precision Requested significant precision, at most53 for this path.
 * @param[out] result Fresh destination assigned a persistent numf_free() owner on acceptance.
 * @return One for agreeing enclosed endpoint roundings, zero outside the bounded domain or for
 * ambiguous rounding, minus one with ENOMEM/EOVERFLOW after native capture failure. Named sources,
 * non-nearest host modes and unbounded intermediates decline. A positive arithmetic majorant covers
 * cancellation, and a separate positive tail majorant governs contraction. No defaults, original
 * sources or host mode change; independent immutable calls are reentrant.
 */
int numf_lambert_sum_short(const numr_t *const sources[3], unsigned weight, int order, size_t count,
                            int coordinate, size_t precision, numf_t **result);

/**
 * @brief Try enclosed short Cartesian Lambert work inside a separated contracting disk.
 * @param sources Three borrowed original pairs for a,q,z; both coordinates are required and unchanged.
 * @param weight Valid polynomial degree, with degrees above two declining this short path.
 * @param order Valid polylogarithm order; orders below minus four decline this short path.
 * @param count Valid finite count through100000 or SIZE_MAX for a contracting infinite section.
 * @param precision Requested significant precision, at most53 for this path.
 * @param[out] result Fresh destination assigned a persistent numc_free() owner only on acceptance.
 * @return One for agreeing independent component enclosure roundings, zero outside the bounded
 * source/disk/mode region or for ambiguity, minus one with ENOMEM/EOVERFLOW after capture failure.
 * Original-source powers are prepared at128 bits; subsequent qfloat work retains a positive norm
 * majorant and an independent omitted-tail bound. No sources, defaults or host mode change;
 * immutable independent calls are reentrant and no temporary component address escapes.
 */
int numc_lambert_sum_short(const numr_t *const sources[3][2], unsigned weight, int order, size_t count,
                            size_t precision, numc_t **result);

/**
 * @brief Round one complete rational root-of-unity cycle using bounded native Cartesian work.
 * @param source Borrowed finite original multiplier pair, unchanged and never retained.
 * @param period Valid cycle length two or four, established by the owning controller.
 * @param degree Private non-positive-order degree; degrees above four decline.
 * @param count Positive finite count through100000, a multiple of period, already validated.
 * @param precision Requested significant precision, at most53 for this path.
 * @param[out] result Fresh destination assigned a persistent numc_free() owner on acceptance.
 * @return One for agreeing coordinate enclosure roundings, zero outside the bounded magnitude,
 * mode or precision region, or for ambiguity; minus one with ENOMEM/EOVERFLOW on capture failure.
 * The identity count*period^degree*Li_(-degree)(a^period) retains a positive norm majorant;
 * exact callers must retain their rational path. No sources, defaults or host mode change;
 * independent immutable calls are reentrant and no temporary address escapes.
 */
int numc_lambert_periodic_short(const numr_t *const source[2], unsigned period, unsigned degree,
                                size_t count, size_t precision, numc_t **result);

/**
 * @brief Form bounded real fractional powers of an exact binary base using enclosed paired work.
 * @param base Borrowed positive finite base2^-m, with integral m in[1,9], unchanged and never retained.
 * @param coordinate Borrowed real capture in[1/64,32], with caller-owned original-source uncertainty.
 * @param working Valid guarded work precision from128 through15840.
 * @param[out] result Fresh destination assigned an independent numf_free() work owner on success.
 * @return One with relative arithmetic error below2^(12-working), zero outside the bounded region,
 * minus one with ENOMEM/EOVERFLOW after native failure. The shared paired kernel's explicit relative
 * error allowance propagates through argument reduction and at most ten squarings; source-capture
 * uncertainty remains the enclosing controller's responsibility. Workspace owners require capture or
 * escape before expiry. Sources, defaults and host mode remain unchanged; immutable calls are reentrant.
 */
int numf_lambert_binary_power_work(const numf_t *base, const numf_t *coordinate, size_t working, numf_t **result);

/**
 * @brief Bound a short recurrence's entire omitted tail by a positive geometric majorant.
 * @param w Upper bound for the current non-zero argument magnitude, below one half on admission.
 * @param q Upper bound for the contracting base magnitude.
 * @param z Upper bound for the original coordinate magnitude, non-negative.
 * @param weight Valid non-negative polynomial degree.
 * @param degree Non-positive polylogarithm degree, or zero for positive orders.
 * @param n Current zero-based term index, at least twice weight on admission.
 * @param accumulated Positive accumulated arithmetic majorant.
 * @param factorial_log Upper logarithmic bound for degree!, with zero for degrees zero and one.
 * @return True only when the positive remainder is below2^-90 times accumulated. Otherwise false;
 * no digits, allocation, errno, source or shared state change. Independent calls are reentrant.
 */
bool num_lambert_short_tail(double w, double q, double z, unsigned weight, unsigned degree, size_t n,
                            double accumulated, double factorial_log);

/**
 * @brief Select exact short-section or shifted power-sum evaluation for a finite moment.
 * @param shift Borrowed valid exact real or Cartesian initial coordinate, unchanged and never retained.
 * @param weight Integer power through64, established by the caller; power zero uses the value one.
 * @param count Finite term count through100000, established by the caller.
 * @return Independent exact sum of (n+shift)^weight for0<=n<count, released with num_destroy(), or
 * invalid with ENOMEM/EOVERFLOW after arithmetic or scope failure. Zero sections and powers retain
 * their exact identities. A bounded arithmetic-cost estimate chooses direct exact powers for short
 * sections or exact integer power sums and shifted Horner evaluation for longer sections.
 * No precision-default, source or host-mode changes occur; immutable independent calls are reentrant.
 */
number_t num_lambert_moment_exact(number_t shift, unsigned weight, size_t count);

/**
 * @brief Evaluate an exact rational non-positive-order polylogarithm for private Lambert work.
 * @param source Borrowed valid exact real or Cartesian argument, unchanged and never retained.
 * @param degree Non-negative degree through32, selecting Li_(-degree); established by the caller.
 * @return Independent exact rational continuation, released with num_destroy(), or invalid with
 * EDOM at the pole one and ENOMEM/EOVERFLOW after arithmetic or scope failure. Zero retains its
 * original Cartesian container. The complete generating polynomial/product precedes floating capture.
 * No public polylogarithm domain is changed, and no source, default or host-mode changes occur;
 * immutable independent calls are reentrant.
 */
number_t num_lambert_polylog_exact(number_t source, unsigned degree);

/**
 * @brief Evaluate a finite Lambert section or a contracting infinite tail with native Cartesian work.
 * @param sources Three borrowed finite pairs for a, q and z. Complete original stored dyadics may
 * be borrowed at their original budget; rounded exact-fraction or named captures retain at least32
 * bits beyond working. Both coordinates are required, remain unchanged and are never retained.
 * @param coordinate_offset Optional original z-minus-half-integer pair, captured separately to retain
 * a tiny distance from an axis. NULL selects the ordinary initial power. Neither address is retained.
 * @param twice_anchor Exact doubled half-integer anchor, used only when coordinate_offset is non-NULL.
 * @param weight Polynomial degree through64, validated by the caller.
 * @param order Integer polylogarithm order in[-32,32], validated by the caller.
 * @param count Finite count through100000, or SIZE_MAX for an infinite section with modulus(q)<1.
 * @param cartesian Whether an original operand has explicit Cartesian storage; implicit scalar
 * polylogarithm cuts use the canonical lower bank instead of inventing an explicit positive zero.
 * @param enclosure Coordinator policy: zero uses wider agreement, one the positive rational enclosure,
 * two the contracting Cartesian rational enclosure, three the contracting positive-order disk enclosure,
 * four the finite separated real rational enclosure, five wider positive dyadic rational work,
 * six its positive-order fixed-word disk, seven a bounded non-real-base disk with native initial admission,
 * eight a bounded alternating real rational section with separate positive arithmetic majorant.
 * Policies one and five permit shortened tail coefficient work; positive disk policies retain wider coefficients.
 * @param working Guarded work budget from128 through15936; final rounding belongs to the coordinator.
 * @param[out] result Fresh two-slot destination assigned independent numf_free() work owners on success.
 * @return One on success, zero when policy seven's initial norm admission declines, or minus one
 * with EINVAL/EDOM/ENOMEM/EOVERFLOW/ERANGE, preserving destinations on decline or failure.
 * A positive geometric/polynomial majorant bounds omitted terms independently of computed cancellation.
 * Final independent wider agreement belongs to the coordinator; this work is not a universal rounding
 * certificate. Workspace results need escape or capture before return. Defaults, host mode and original
 * sources remain unchanged, and independent immutable calls are reentrant.
 */
int numc_lambert_sum_work(const numf_t *const sources[3][2], const numf_t *const coordinate_offset[2],
                            int twice_anchor, unsigned weight, int order, size_t count,
                            bool cartesian, unsigned enclosure, size_t working, numf_t *result[2]);
