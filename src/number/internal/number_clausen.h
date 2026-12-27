/**
 * @file number_clausen.h
 * @brief Controlled native integer-order Clausen evaluation and immutable coefficient views.
 *
 * The numerical facade and the independent finite/Cartesian implementations consume these
 * declaration-only facilities. Read-only coefficient views expose no cache-controller or concrete
 * storage layout. Public callers use number-t.h; work helpers retain explicit accuracy/resource
 * contracts and must not be mistaken for independently rounded public operations.
 *
 * This interface is private to Number and its own verification clients. Other modules use
 * number-t.h or the controlled Number facades in src/internal/.
 *
 */
#pragma once
#if !defined(MARS_NUMBER_CLAUSEN_INTERNAL_ACCESS) && \
    (!defined(__INTELLISENSE__) || !defined(__INCLUDE_LEVEL__) || __INCLUDE_LEVEL__ > 0)
#error "Define MARS_NUMBER_CLAUSEN_INTERNAL_ACCESS immediately before this header"
#endif

#include <stddef.h>
#include <stdbool.h>

/** @brief Private finite owner; release returned owners with numf_free(). */
typedef struct _numf_t numf_t;

/** @brief Borrowed original real-only value, never retained by the prototype. */
typedef struct _numr_t numr_t;

/** @brief Private Cartesian owner consisting of two real-only components; release with numc_free(). */
typedef struct _numc_t numc_t;

/** @brief Read-only expansion generation, borrowed for process lifetime and never released or changed. */
typedef struct {
    size_t lower_count; /**< Number of lower polynomial coefficients in ascending squared powers. */
    const numf_t *const *lower; /**< Borrowed immutable signed lower coefficients. */
    const numf_t *const *tail; /**< Borrowed positive tail coefficients; requested count is readable. */
    const numf_t *pole; /**< Borrowed signed reciprocal factorial multiplying the logarithmic term. */
    const numf_t *harmonic; /**< Borrowed positive harmonic number, or endpoint ln(2). */
} clausen_expansion_view_t;

/**
 * @brief Borrow a complete immutable real-coefficient Clausen expansion for Cartesian consumers.
 * @param order Integer order from three through4096.
 * @param endpoint True selects the pi-centred expansion, false the origin expansion.
 * @param working Valid guarded precision, at most16000 bits.
 * @param count Positive number of tail coefficients, at most22000.
 * @param[out] view Required destination assigned read-only process-lifetime coefficient views on success.
 * @return True on success, false with EINVAL/ENOMEM/EOVERFLOW/ERANGE preserving view. Never destroy
 * or mutate any returned coefficient. Generation growth is synchronised and retains existing views;
 * no source or defaults change. Public callers use number-t.h rather than this private draft interface.
 */
bool numf_clausen_expansion_borrow(unsigned order, bool endpoint, size_t working, size_t count,
                                   clausen_expansion_view_t *view);

/**
 * @brief Borrow coefficients of the Clausen inversion polynomial centred on pi.
 * @param order Integer order from three through4096.
 * @param working Valid guarded precision, at most16000 bits.
 * @return Borrowed immutable ascending coefficients for powers with the parity of order, or NULL
 * with EINVAL/ENOMEM/EOVERFLOW/ERANGE. There are floor(order/2)+1 entries; the last is1/(2*order!).
 * The variable is i*(theta-pi), and the remaining coefficients are eta(order-k)/k!.
 * Never mutate or free these process-lifetime owners. Growth is synchronised, old generations remain
 * valid, defaults are unchanged and independent immutable calls are reentrant.
 */
const numf_t *const *numf_clausen_inversion_borrow(unsigned order, size_t working);

/**
 * @brief Borrow a positive integer zeta coefficient from the shared native generation.
 * @param order Integer exponent from two through4096.
 * @param working Valid required significant bits, at most16000.
 * @param[out] error Optional destination assigned the absolute error exponent on success.
 * @return Immutable process-lifetime finite value, or NULL with EINVAL/ENOMEM/EOVERFLOW/ERANGE.
 * Never mutate or free it. Old generations survive precision growth, publication is synchronised,
 * sources/defaults remain unchanged and independent immutable consumers are reentrant.
 */
const numf_t *numf_clausen_positive_borrow(unsigned order, size_t working, __int128 *error);

/**
 * @brief Evaluate the real integer-order Clausen family with native rounded error intervals.
 * @param order Positive integer order; order two delegates to the qualified existing path.
 * @param source Borrowed original real value, unchanged and never retained.
 * @param precision Final significant bits from one through8192; work is bounded by16000 bits.
 * @return Independent numf_free() owner, or NULL with EINVAL/EDOM/ENOMEM/EOVERFLOW/ERANGE. Both
 * origin and pi-centred Bernoulli expansions retain their source/reduction uncertainty and analytic tail.
 * Large orders select bounded Fourier work. Finite-only order-one poles are rejected with EDOM.
 * Published results escape temporary work, cache generations remain immutable, and no numerical reference,
 * source or precision-default change is involved. Independent immutable calls are reentrant.
 */
numf_t *numf_clausen_order(unsigned long order, const numr_t *source, size_t precision);

/**
 * @brief Attempt bounded Fourier work for a large real Clausen order.
 * @param order Integer order at least three, unchanged.
 * @param angle Borrowed centred real angle of magnitude at most pi, captured at working precision.
 * @param working Guarded significant bits, at least32, unchanged.
 * @param[out] result Required fresh slot assigned a numf_free() work owner only on success.
 * @param[out] error Required fresh destination assigned an absolute error exponent on success.
 * @return One after an enclosed sum, zero if more than15 Fourier terms would be required, minus
 * one with EINVAL/ENOMEM/EOVERFLOW/ERANGE. Even orders factor out sin(angle) and evaluate bounded
 * Chebyshev polynomials, retaining tiny values. The original-source capture/reduction uncertainty
 * remains the caller's responsibility. No defaults or source change; workspace results must escape
 * before retention, and independent immutable calls are reentrant.
 */
int numf_clausen_fourier_work(unsigned long order, const numf_t *angle, size_t working,
                              numf_t **result, __int128 *error);

/**
 * @brief Borrow native reciprocal integer powers for an integer-order polylogarithm series.
 * @param order Integer power from one through4096.
 * @param working Valid guarded precision, at most16000 bits.
 * @param count Required coefficient count from one through22000; entry k-1 represents k^(-order).
 * @return Immutable process-lifetime coefficient array, or NULL with EINVAL/ENOMEM/EOVERFLOW/ERANGE.
 * Never free or mutate the returned owners. Exact power-of-two coefficients are retained; other native
 * powers use at least64 extra work bits. Generation growth is synchronised and preserves old views.
 * No numerical reference, source mutation, default change or temporary pointer escapes.
 */
const numf_t *const *numf_polylog_integer_coefficients(unsigned order, size_t working, size_t count);

/**
 * @brief Evaluate the private general-order principal holomorphic Clausen family.
 * @param order Positive integer order, at most4096; order two delegates to its qualified existing path.
 * @param source Borrowed genuinely non-real Cartesian value, unchanged and never retained.
 * @param precision Final significant bits from one through8192.
 * @return Independent numc_free() owner, or NULL with EINVAL/EDOM/ENOMEM/EOVERFLOW/ERANGE. Vertical
 * cuts at Re(theta)=2*k*pi are excluded. Origin/pi expansions and a contracting polylogarithm plus
 * inversion polynomial retain source, arithmetic and tail uncertainty before separate component rounding.
 * No defaults or host mode change; scratch does not escape and immutable calls are reentrant.
 */
numc_t *numc_clausen_order(unsigned long order, const numc_t *source, size_t precision);
