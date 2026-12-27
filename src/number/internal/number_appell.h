/**
 * @file number_appell.h
 * @brief Declaration-only original-source Lauricella work shared by the facade and Numc.
 *
 * Only borrowed real-component sources, finite result owners and an absolute error exponent cross
 * this controlled boundary. Recurrence controllers, bound storage and concrete numerical layouts
 * remain private. Public callers use number-t.h.
 *
 * This interface is private to Number and its own verification clients. Other modules use
 * number-t.h or the controlled Number facades in src/internal/.
 *
 */
#pragma once
#if !defined(MARS_NUMBER_APPELL_INTERNAL_ACCESS) && \
    (!defined(__INTELLISENSE__) || !defined(__INCLUDE_LEVEL__) || __INCLUDE_LEVEL__ > 0)
#error "Define MARS_NUMBER_APPELL_INTERNAL_ACCESS immediately before this controlled interface"
#endif

#include <stdbool.h>
#include <stddef.h>

/** @brief Opaque borrowed real component; its original owner must outlive the work call. */
typedef struct _numr_t numr_t;

/** @brief Opaque finite owner; returned coordinates require numf_free() or workspace capture. */
typedef struct _numf_t numf_t;

/**
 * @brief Evaluate bounded Lauricella F_D work using the defining generating function.
 * @param sources Borrowed real/imaginary pointer pairs for a,c,b[0],x[0],...,b[m-1],x[m-1].
 * The caller proves every source valid; series work also requires Re(c)>=1/2.
 * The array has4+4*variables readable entries.
 * Original ordinary values remain unchanged; exact and named values regenerate at each work budget.
 * @param variables Number m of active non-zero arguments, from one through16.
 * @param product_identity Caller-proved equality of the original common and lower parameters,
 * excluding non-positive real integers; selects the factored product instead of series work.
 * @param working Significant work budget from64 through15936; the caller owns final rounding.
 * @param[out] result Required fresh pair assigned independent numf_free() owners only on success.
 * Both coordinates are assigned; absent imaginary work becomes an ordinary floating zero.
 * @param[out] error Required destination for a common absolute coordinate error exponent.
 * @return True on completion, otherwise false with EINVAL/ERANGE/ENOMEM/EOVERFLOW and unchanged
 * output destinations. Work admits argument one-norms below1/2 and total upper b one-norm below256;
 * series work also bounds a and c one-norms below256. Selected checks cover arguments through7/16
 * and parameter one-norms through128, retaining room for upward bound rounding. At most65536
 * total-degree updates are permitted. Scaled positive bounds propagate arithmetic and source errors;
 * an independent defining-series majorant controls the omitted tail. Work follows temporary-region
 * lifetimes and needs capture or escape before expiry. No source, default, host rounding or public
 * representation is changed; separate immutable calls are reentrant. Broader continuation is unsupported.
 */
bool numc_appell_fd_work_parts(const numr_t *const *sources, size_t variables, bool product_identity, size_t working,
                               numf_t *result[2], __int128 *error);

/**
 * @brief Attempt an enclosed real Appell F1 recurrence with exact dyadic factors and word storage.
 * @param sources Twelve borrowed real/imaginary component pointers for a,c,b1,x,b2,y; all remain unchanged.
 * @param precision Requested final significant bits, from one through8192.
 * @param[out] result Required fresh destination assigned an independent numf_free() owner only on acceptance.
 * @return One when both absolute-error endpoints round equally, zero for unsupported sources or
 * ambiguous rounding, or minus one with allocation/arithmetic errno. Admission proves real unnamed
 * dyadics with at most32 significant source bits and scales from-16 through8, 0<a<=128, c=a+1,
 * |b1|,|b2|<=128, |x|,|y|<1/2 and |x+y|+|xy|<=7/8. A single bounded word workspace retains exact
 * linear factors, signed coefficient and weight quotients, and their truncation radii. Wider ordinary
 * and named b/x coordinates use full word factors, source/formation radii and exact small positive
 * rising differences c-a from one through three. A separately bounded defining-series tail precedes
 * final rounding. Unsupported data retain the wider original-source path.
 * The owner follows the calling temporary region and needs capture before expiry. No source,
 * default or host-mode change occurs; disjoint immutable calls are reentrant.
 */
int numc_appell_fd_fixed_real(const numr_t *const *sources, size_t precision, numf_t **result);

/**
 * @brief Attempt an enclosed Cartesian F1 recurrence with exact Gaussian dyadics and word quotients.
 * @param sources Twelve borrowed original component pointers for a,c,b1,x,b2,y, unchanged and never retained.
 * @param precision Requested final significant bits from one through8192.
 * @param real_result Caller-proved real result from original parameter symmetry, permitting an exact zero
 * imaginary output; rounded work must never establish this flag.
 * @param[out] result Required fresh two-slot array assigned independent numf_free() owners only on acceptance.
 * @return One after independent component endpoint agreement, zero for unsupported or ambiguous work,
 * minus one with construction/allocation errno. Sources must be unnamed dyadics with at most32 significant
 * bits and scales from-16 through8. Admission proves c=a+1, non-negative Re(a), 0<|Re(a)|+|Im(a)|<=128,
 * |a|_1<=Re(c), |b1|_1,|b2|_1<=128, argument one-norms below1/2 and |x+y|_1+|xy|_1<=7/8.
 * Exact Gaussian factors advance linearly; each signed coefficient/weight quotient retains an explicit
 * grid-unit radius. An independent geometric/binomial tail precedes final rounding. Result work needs
 * capture before its temporary region expires. No source/default/host-mode change occurs; separate
 * immutable calls are reentrant and the wider original-source path remains the fallback.
 */
int numc_appell_fd_fixed_complex(const numr_t *const *sources, size_t precision, bool real_result, numf_t *result[2]);

/**
 * @brief Attempt enclosed finite Appell work without constructing intermediate exact fraction owners.
 * @param sources Twelve borrowed original real/imaginary pointers for a,c,b1,x,b2,y, unchanged and not retained.
 * @param degree Caller-proved required terminating total degree from one through64; lower poles through
 * this degree must still be respected. Ordinary stored coordinates remain complete and named sources regenerate.
 * @param precision Requested final significant bits from one through8192, unchanged.
 * @param real_result Caller-proved real result from original sources; permits an exact imaginary zero.
 * @param[out] result Required fresh two-slot array assigned independent numf_free() owners only on acceptance.
 * @return One after absolute-error endpoint agreement, zero for unsupported or ambiguous work, minus one
 * with construction/allocation errno. Admission requires Re(c)>1/4, a/c and total b one-norms below256,
 * argument one-norms below2^128 and a bounded guarded attempt through1024 extra bits. Finite coefficient,
 * source-capture, common-weight and sum errors are propagated; there is no discarded infinite tail.
 * Unsupported data retain complete exact polynomial evaluation. Owners need capture before workspace
 * expiry. Inputs, defaults and host modes remain unchanged; immutable independent calls are reentrant.
 */
int numc_appell_fd_finite(const numr_t *const *sources, size_t degree, size_t precision,
                          bool real_result, numf_t *result[2]);

/**
 * @brief Evaluate native four-state Appell F2, F3 or F4 work from complete original coordinates.
 * @param family Required family index2,3 or4, unchanged.
 * @param sources Borrowed original real/imaginary pointer pairs in the corresponding public API order.
 * F2/F3 require14 readable non-NULL pointers; F4 requires12. Sources stay unchanged and are never retained.
 * @param degree Caller-proved finite total degree from one through64, or SIZE_MAX for the infinite series.
 * @param precision Requested final significant bits, from one through8192; selects the separate tail target.
 * @param working Guarded work precision at least precision+64, below the host extended exponent limit minus256.
 * @param[out] result Required fresh pair assigned independent numf_free() work owners only on success.
 * @param[out] error Required destination for a common absolute coordinate error exponent.
 * @return True for enclosed work, false with EINVAL/ERANGE/ENOMEM/EOVERFLOW for invalid, unsupported,
 * ambiguous or exhausted work. The initial rectangle requires real parts of active lower parameters>3/4,
 * source one-norms<32, and bounded common-upper sums<32. Infinite radii are4/3 times |x|_1+|y|_1 for F2,
 * max(|x|_1,|y|_1) for F3, or(sqrt(|x|_1)+sqrt(|y|_1))^2 for F4, and must be below1/2.
 * An independent positive rising-factorial majorant supplies the omitted total degrees. Positive host
 * bounds require at least64 significand bits; mathematical digits always use native finite arithmetic.
 * The F3 defining-convolution fallback handles its auxiliary x+y=0 singularity. Work needs capture
 * before workspace expiry; no source/default/host-mode mutation occurs and independent calls are reentrant.
 */
bool numc_appell_family_work_parts(unsigned family, const numr_t *const *sources, size_t degree,
                                   size_t precision, size_t working, numf_t *result[2], __int128 *error);
