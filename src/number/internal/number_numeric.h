/**
 * @file number_numeric.h
 * @brief Controlled publication and real/complex dispatch for public numerical handles.
 *
 * The facade and owning real/complex implementations share transfers without exposing finite or complex
 * storage. Exact owners retain their existing scope policy; new floating/complex roots register once.
 *
 * This interface is private to Number and its own verification clients. Other modules use
 * number-t.h or the controlled Number facades in src/internal/.
 *
 */
#pragma once
#if !defined(MARS_NUMBER_NUMERIC_INTERNAL_ACCESS) && \
    (!defined(__INTELLISENSE__) || !defined(__INCLUDE_LEVEL__) || __INCLUDE_LEVEL__ > 0)
#error "Define MARS_NUMBER_NUMERIC_INTERNAL_ACCESS immediately before this header"
#endif

#define MARS_NUMBER_REAL_INTERNAL_ACCESS
#include "number_real.h"
#define MARS_NUMBER_MATH_INTERNAL_ACCESS
#include "number_math.h"

/** @brief Opaque complex owner; its components remain real-only values. */
typedef struct _numc_t numc_t;

/** @brief Concrete sign policy, defined by Number's owning dispatch interface. */
typedef enum _number_sign_mode_t number_sign_mode_t;

/**
 * @brief Publish a previously validated discrete mathematical value without an intermediate owner.
 * @param literal Required borrowed finite zero/unit/two, infinity or NaN recipe from the limit dispatcher,
 * or an equivalent validated recipe, unchanged and never retained. Finite magnitudes must be zero,
 * one or two; NaN has no sign. The recipe need only remain alive for this call.
 * @param precision Valid significant precision already established by the caller's live operands.
 * @return Independent public owner released with num_destroy(), or invalid with ENOMEM after allocation
 * or scope-registration failure. The result retains its precision after later default changes and never
 * refers to temporary workspace storage. Inputs/defaults/host mode are unchanged; calls are reentrant.
 */
number_t num_float_literal(const numf_literal_t *literal, size_t precision);

/** @brief Direct-index mathematical families admitting discrete real-axis limits. */
typedef enum _num_limit_family_t {
    NUM_LIMIT_ERF, /**< Error function. */
    NUM_LIMIT_ERFC, /**< Complementary error function. */
    NUM_LIMIT_ERFINV, /**< Principal inverse error function. */
    NUM_LIMIT_ERFCINV, /**< Principal inverse complementary error function. */
    NUM_LIMIT_EI, /**< Real principal-value exponential integral. */
    NUM_LIMIT_E1, /**< Real principal-value exponential tail integral. */
    NUM_LIMIT_LI, /**< Principal logarithmic integral. */
    NUM_LIMIT_NORMAL_CDF, /**< Standard Gaussian cumulative function. */
    NUM_LIMIT_NORMAL_PDF, /**< Standard Gaussian density. */
    NUM_LIMIT_NORMAL_LOGPDF, /**< Analytic standard Gaussian log density. */
    NUM_LIMIT_NORMAL_PDFINV, /**< Non-negative Gaussian density inverse. */
    NUM_LIMIT_NORMAL_LOGPDFINV, /**< Non-negative Gaussian log-density inverse. */
    NUM_LIMIT_GAMMA, /**< Scalar Gamma classified-input conventions. */
    NUM_LIMIT_LOGGAMMA, /**< Scalar log-Gamma classified-input conventions. */
    NUM_LIMIT_DIGAMMA, /**< Scalar digamma classified-input conventions. */
    NUM_LIMIT_TRIGAMMA, /**< Scalar positive first digamma derivative at positive infinity. */
    NUM_LIMIT_TETRAGAMMA, /**< Scalar negative second digamma derivative at positive infinity. */
    NUM_LIMIT_GAMMA_INVERSE, /**< NaN propagation and non-finite rejection for scalar Gamma inverses. */
    NUM_LIMIT_ZETA, /**< Scalar zeta limit one at positive infinity and NaN elsewhere. */
    NUM_LIMIT_ZETA_DERIVATIVE, /**< Scalar first zeta derivative limit zero at positive infinity. */
    NUM_LIMIT_COUNT /**< Exclusive family bound. */
} num_limit_family_t;

/**
 * @brief Recognise a mathematical pole or non-finite limit before finite numerical work.
 * @param source Borrowed valid scalar or Cartesian source, unchanged and never retained.
 * @param family Valid direct-index mathematical family; callers validate their dispatch identity.
 * @param precision Valid final significant budget, or zero to derive effective original-source
 * precision only after recognising a limit. Zero avoids repeated metadata work on ordinary inputs.
 * @param[out] result Required destination assigned an independent num_destroy() owner only on success.
 * @return One for a completed limit, zero for ordinary or currently unsupported input, or minus one
 * with EINVAL/ENOMEM/EOVERFLOW on failure. Only real axes are admitted. Exact endpoints and ordinary
 * dyadics are recognised without rounding named identities. Cartesian imaginary zeros follow the
 * real derivative's sign; a NaN real-axis source gives two NaN components. Results honour ordinary
 * temporary scopes, retain precision, and outlive original source scopes when detached. Defaults and
 * host rounding are unchanged; immutable sources and independent destinations permit reentrant calls.
 */
int num_special_limit(number_t source, num_limit_family_t family, size_t precision, number_t *result);

/**
 * @brief Multiply bounded Gaussian integers without allocating numerical owners.
 * @param ar Signed real coordinate of the first borrowed value.
 * @param ai Signed imaginary coordinate of the first borrowed value.
 * @param br Signed real coordinate of the second borrowed value.
 * @param bi Signed imaginary coordinate of the second borrowed value.
 * @param[out] real Required real destination, distinct from imaginary; assigned only on success.
 * @param[out] imaginary Required imaginary destination; assigned only on success.
 * @return True when all intermediate products and sums fit signed128 bits. False leaves both
 * outputs unchanged; invalid destinations set EINVAL, while overflow preserves errno so callers
 * can select wider arithmetic. Arguments are copied, no storage is retained and calls are reentrant.
 */
bool num_gaussian128_product(__int128 ar, __int128 ai, __int128 br, __int128 bi,
                              __int128 *real, __int128 *imaginary);

/**
 * @brief Evaluate native real q-digamma work from original source components.
 * @param sources Six borrowed real components: positive base, its original difference from one
 * (or unused zero when no separate cancellation offset is needed),
 * positive shifted argument, shifted argument minus one, original argument and its original difference
 * from three halves. Named original arguments regenerate that last difference during work. Never retained.
 * @param shifts Number of backward real recurrence terms, from zero through 1024.
 * @param reciprocal Whether the original base exceeds one; the kernel reduces to its reciprocal.
 * @param step Proved binary power of the reduced base, from one through sixteen, or zero for general work.
 * @param start Proved positive integral exponent of the initial reduced power, or zero for general work.
 * @param precision Valid final significant result budget.
 * @return Independent numf_free() owner, or NULL with EINVAL/EDOM/ENOMEM/EOVERFLOW/ERANGE. The
 * geometric tail is bounded before termination; final rounding uses accepted short enclosures or
 * independently wider agreement. Near-one and near-pole offsets retain original digits. A million-term resource bound
 * can reject bases too close to one. Sources, defaults and host mode remain unchanged; reentrant.
 */
numf_t *numf_qdigamma_real(const numr_t sources[6], unsigned shifts, bool reciprocal,
                          unsigned step, unsigned start, size_t precision);

/**
 * @brief Evaluate real digamma from an unchanged original source at a composing family's budget.
 * @param value Borrowed valid real or real-valued Cartesian value, unchanged and never retained.
 * @param precision Required valid final significant bits, independent of the source's stored precision.
 * @return Independent num_destroy() owner, or invalid with EINVAL/EDOM/ENOMEM/EOVERFLOW/ERANGE.
 * Original exact and named values regenerate on enclosure retries; ordinary digits and pole offsets
 * are retained. Defaults and host rounding remain unchanged; immutable independent calls are reentrant.
 */
number_t num_digamma_precision(number_t value, size_t precision);

/**
 * @brief Attempt bounded Cartesian q-digamma with a positive real base and non-real argument.
 * @param sources Borrowed original real components: base, argument real part and argument imaginary part.
 * @param precision Requested significant bits, from one through53 for this bounded path.
 * @param[out] result Fresh required destination assigned an independent numc_free() owner only on acceptance.
 * @return One for agreeing coordinate enclosure endpoints, zero for unsupported input, host mode or
 * ambiguous rounding, or minus one with EINVAL/ENOMEM/EOVERFLOW. Reduced bases lie in[1/16,15/16],
 * argument coordinates in[-4,32] and[-4,4], and every series denominator stays at least1/128 from zero.
 * The wider general family remains the fallback. Sources, defaults and host mode stay unchanged;
 * no workspace address escapes and immutable independent calls are reentrant.
 */
int numc_qdigamma_short(const numr_t sources[3], size_t precision, numc_t **result);

/**
 * @brief Enclose real integer-order Bessel J or I directly from an original real source.
 * @param source Borrowed live non-zero real-only operand with magnitude at most1000, unchanged and never retained.
 * @param order Non-negative cylinder order from zero through1000.
 * @param modified True selects I; false selects J.
 * @param precision Requested significant bits, bounded by guarded work below63840 bits.
 * @return Independent numf_free() owner, or NULL with EINVAL/ENOMEM/EOVERFLOW/ERANGE. A quadratic-ulp
 * recurrence allowance and geometric tail precede exact endpoint rounding. Exact/named inputs regenerate
 * at wider budgets, and ordinary stored digits remain original. Scratch does not escape; defaults and
 * host mode stay unchanged and independent immutable calls are reentrant.
 */
numf_t *numf_bessel_integer(const numr_t *source, unsigned long order, bool modified, size_t precision);

/**
 * @brief Enclose a real integer-order Struve H or L value directly from its original coordinate.
 * @param source Borrowed non-zero original real source with magnitude at most1000, unchanged and never retained.
 * @param order Signed integer cylinder order from minus1000 through1000.
 * @param modified True selects L; false selects H.
 * @param precision Requested significant bits, with guarded work below63840.
 * @return Independent numf_free() owner, or NULL with EINVAL/ENOMEM/EOVERFLOW/ERANGE. Exact double
 * factorials and pi determine the leading coefficient; signed scalar recurrence shares the Bessel
 * product/quotient kernels. A quadratic working-ulp allowance and decreasing-ratio tail precede
 * identical endpoint rounding. Exact/named coordinates regenerate; ordinary stored digits remain
 * fixed. No source/default/host-mode changes occur; scratch stays private and calls are reentrant.
 */
numf_t *numf_struve_integer(const numr_t *source, long order, bool modified, size_t precision);

/**
 * @brief Enclose a bounded positive-real Bessel J or I series of order three halves.
 * @param source Borrowed original positive real coordinate at most two, established by the caller;
 * exact and named values recapture at wider budgets, while ordinary stored digits remain unchanged.
 * @param modified True selects I; false selects J.
 * @param precision Requested significant bits, with guarded work limited below 63840.
 * @return Independent numf_free() owner, or NULL with EINVAL/ENOMEM/EOVERFLOW/ERANGE. The leading
 * x*sqrt(x)*sqrt(2/pi)/3 coefficient avoids circular cancellation and general Gamma evaluation.
 * A quadratic working-ulp allowance and a decreasing-ratio tail precede identical endpoint rounding.
 * No source, default or host-mode mutation occurs; scratch remains private and immutable calls are reentrant.
 */
numf_t *numf_bessel_three_halves(const numr_t *source, bool modified, size_t precision);

/**
 * @brief Enclose the real order derivative of a cylinder function at a non-positive integer.
 * @param source Borrowed original positive real coordinate in[1/2,2], established by the caller;
 * ordinary stored digits remain fixed and exact sources recapture at every budget. Never retained.
 * @param magnitude Integer centre is minus this magnitude, from zero through four.
 * @param modified True selects I; false selects J.
 * @param working Significant work precision from65 through63712, selected by the enclosing family.
 * @param[out] error Required destination assigned an absolute binary radius exponent on success.
 * @return Independent numf_free() approximation owner, or NULL with EINVAL/ENOMEM/EOVERFLOW/ERANGE.
 * The harmonic-weighted series, finite backward polynomial and original coordinate capture have
 * a common explicit error allowance; this is work for a composing enclosure, not final rounding.
 * Scratch is released, no source/default/host-mode change occurs and immutable calls are reentrant.
 */
numf_t *numf_bessel_order_derivative(const numr_t *source, unsigned magnitude, bool modified,
                                    size_t working, __int128 *error);

/**
 * @brief Enclose the real order derivative of Struve H or L at order minus three halves.
 * @param source Borrowed original positive real coordinate in[1/2,2], established by the caller;
 * exact/named values regenerate on capture and ordinary stored digits remain unchanged. Never retained.
 * @param modified True selects L; false selects H.
 * @param working Significant work precision from65 through63712, selected by the enclosing family.
 * @param[out] error Required destination assigned an absolute binary radius exponent only on success.
 * @return Independent numf_free() approximation owner, or NULL with EINVAL/ENOMEM/EOVERFLOW/ERANGE.
 * A harmonic-weighted half-order series and its finite backward coefficient avoid division by
 * a nearby order pole. Source capture, work rounding and geometric tail have an explicit common
 * allowance. This supplies composing work, not final rounding. No source/default/host-mode changes
 * occur, scratch is released and immutable calls are reentrant.
 */
numf_t *numf_struve_order_derivative(const numr_t *source, bool modified, size_t working, __int128 *error);

/**
 * @brief Enclose a positive-real integer-order Bessel Y or K directly from its original coordinate.
 * @param source Borrowed original positive real coordinate at most1000, unchanged and never retained.
 * @param order Non-negative integer order at most1000; the public coordinator handles negative-order parity.
 * @param modified True selects K; false selects Y.
 * @param precision Valid requested significant-bit budget, with guarded work below63840.
 * @return Independent numf_free() owner, or NULL with EINVAL/ENOMEM/EOVERFLOW/ERANGE. Harmonic-weighted
 * series, a finite backward polynomial, logarithmic amplification and geometric tails carry an explicit
 * work allowance before identical endpoint rounding. Tiny orders zero/one use analytic remainder
 * enclosures and decline to the full series when ambiguous. Exact/named sources regenerate; ordinary
 * digits remain fixed. Defaults, sources and host mode stay unchanged; immutable calls are reentrant.
 */
numf_t *numf_bessel_second_integer(const numr_t *source, unsigned long order, bool modified, size_t precision);

/**
 * @brief Attempt an order-one Y/K reciprocal enclosure for an already classified ordinary positive owner.
 * @param source Borrowed live ordinary non-zero positive owner, unchanged and never retained; names are excluded.
 * @param modified True selects K1, false selects Y1.
 * @param precision Valid final significant precision at most63796, established by the numerical dispatcher.
 * @param[out] result Required fresh destination, assigned only on success; release with numf_free().
 * @return One for a persistent final owner, zero outside the analytic region or on ambiguity,
 * minus one with ENOMEM/EOVERFLOW for numerical failure. Caller-proved type/sign/budget checks are not
 * repeated. The endpoint certificate includes the analytic remainder and working errors. Inputs,
 * defaults, host mode and failed destinations stay unchanged; independent immutable calls are reentrant.
 */
int numf_bessel_second_tiny_one(const numf_t *source, bool modified, size_t precision, numf_t **result);

/**
 * @brief Enclose real principal Lommel s for bounded integer parameters using native cylinder terms.
 * @param source Borrowed original finite real coordinate with magnitude at most1000; unchanged and never retained.
 * @param mu First integer parameter from minus1000 through1000.
 * @param nu Second integer parameter from minus1000 through1000.
 * @param precision Valid requested significant-bit budget at most63000, established by the dispatcher.
 * @return Independent numf_free() owner, or NULL with EDOM for a parameter pole or undefined zero limit,
 * ENOMEM/EOVERFLOW/ERANGE for allocation, resource or exhausted convergence failure. Signed leading powers,
 * exact integer divisors, shared fused products, cumulative work bounds and a decreasing geometric tail
 * precede identical endpoint rounding. Exact/named arguments regenerate during retries; ordinary input
 * digits stay fixed. Sources, defaults and host modes remain unchanged; immutable calls are reentrant.
 */
numf_t *numf_lommel_integer(const numr_t *source, long mu, long nu, size_t precision);

/**
 * @brief Enclose real Lommel s from original parameters and preclassified exact offsets.
 * @param sources Required readable three-entry array of borrowed real mu, nu and positive argument views.
 * All coordinates have magnitude at most1000 and remain unchanged; the argument must be non-zero.
 * @param offsets Readable three-entry array of mu+1, mu+1-nu and mu+1+nu views. Ordinary parameters
 * have been combined exactly; named parameters regenerate from sources during work. NULL instead
 * requires the caller-proved region mu>=0 and abs(nu)<=3/4, whose offsets stay at least one quarter from poles.
 * @param conditioning Non-negative extra bits covering original distances from all parameter poles.
 * The caller has excluded exact poles before this entry and established the finite resource bounds.
 * @param precision Requested significant bits, from one through63768; public finals are at most63000.
 * @return Independent numf_free() owner, or NULL with ENOMEM/EOVERFLOW/ERANGE on construction, resource
 * or convergence failure. Native leading power, fresh shifted divisors, accumulated error and a geometric
 * tail accompany identical endpoint rounding. Elementary kernels retain their own qualification limits;
 * this is not a universal rounding certificate. Inputs, defaults and host modes remain unchanged;
 * views are never retained beyond the call and independent immutable calls are reentrant.
 */
numf_t *numf_lommel_real(const numr_t *sources, const numr_t *offsets, size_t conditioning, size_t precision);

/**
 * @brief Evaluate guarded Cartesian integer-order Bessel Y or K work without connection-formula poles.
 * @param source Borrowed original real/imaginary coordinates, readable for two entries and unchanged.
 * @param order Non-negative integer order at most1000; original negative-order parity belongs to the caller.
 * @param modified True selects K; false selects Y.
 * @param working Significant work budget below63840, selected by the enclosing original-source refinement.
 * @return Independent numc_free() owner, or NULL with EINVAL/ENOMEM/EOVERFLOW/ERANGE. This work result
 * requires outer independently widened agreement before final publication; it is not a universal
 * rounding certificate. The harmonic series and finite polynomial share native Cartesian arithmetic;
 * the principal logarithm preserves signed cut banks. No source/default/host-mode mutation or scratch
 * retention occurs, and independent immutable calls are reentrant.
 */
numc_t *numc_bessel_second_integer_work(const numr_t source[2], unsigned long order, bool modified, size_t working);

/**
 * @brief Prove a zero of the finite positive-integer upper-Gamma polynomial from original coordinates.
 * @param coordinate Two borrowed original real-only coordinates in real/imaginary order, unchanged.
 * @param shape Original positive integral shape from one through64, established by the caller.
 * @return One for an exact polynomial zero, zero for a non-zero value or unsupported named/extreme
 * coordinate, and minus one with EINVAL/ENOMEM/EOVERFLOW after failure. Exact native rational Horner
 * work evaluates sum((shape-1)!*z^k/k!); rounded floating coordinates are captured as their full stored
 * dyadics. Every temporary is released, no source address escapes, and immutable calls are reentrant.
 */
int num_gamma_inc_polynomial_zero(const numr_t coordinate[2], unsigned shape);

/**
 * @brief Evaluate a real incomplete-Gamma tail from both original real components.
 * @param shape Borrowed finite original shape, unchanged and never retained.
 * @param coordinate Borrowed original real coordinate, allowed to alias shape, unchanged.
 * Negative coordinates require an original integral shape; other principal continuations use Numc.
 * @param twice_shape Exact original twice-shape when it fits int, or INT_MIN when unavailable.
 * The public coordinator derives this trait without rounding a non-dyadic or named source.
 * @param kind Valid direct tail column; original lower poles and regularised pole identities are
 * handled by the enclosing public family before entry.
 * @param precision Valid requested final significant bits, with guarded work limited below65536.
 * @return Independent numf_free() owner, or NULL with EINVAL/EDOM/ENOMEM/EOVERFLOW/ERANGE.
 * Every refinement recaptures the originals. Positive series and shared Gamma/error work retain
 * explicit radii; continued-fraction and wider continuation policies retain experimental guarded
 * agreement where an enclosure is unavailable. Defaults, host modes and sources are unchanged,
 * no scratch escapes and independent immutable calls are reentrant.
 */
numf_t *numf_gamma_inc(const numr_t *shape, const numr_t *coordinate, int twice_shape,
                        numf_gamma_inc_kind_t kind, size_t precision);

/**
 * @brief Evaluate principal Cartesian incomplete Gamma from original independently typed components.
 * @param sources Four borrowed live real components in shape-real, shape-imaginary, coordinate-real,
 * coordinate-imaginary order, unchanged and never retained. Entries may alias the same source value.
 * @param twice_shape Exact twice-shape for an original real bounded half integer, otherwise INT_MIN.
 * @param kind Valid direct tail column; the public caller handles proved lower poles and normalised
 * pole identities. Negative-real coordinates use the principal logarithm and signed cut side.
 * @param precision Valid final significant bits for both persistent Numr components.
 * @return Independent numc_free() owner, or NULL with EINVAL/EDOM/ENOMEM/EOVERFLOW/ERANGE.
 * Original components regenerate on each guarded attempt. No public intermediate value or external
 * numerical backend supplies digits. Documented finite resources and experimental component
 * enclosures or rounded agreement remain separate from universal rounding certification. No source/default/host-mode change
 * or scratch escape occurs; immutable calls with separate owners are reentrant.
 */
numc_t *numc_gamma_inc(const numr_t sources[4], int twice_shape,
                        numf_gamma_inc_kind_t kind, size_t precision);

/**
 * @brief Enclose a bounded Pochhammer series divided by its original complex shape.
 * @param sources Borrowed four original real-only components in shape-real, shape-imaginary,
 * coordinate-real, coordinate-imaginary order, unchanged and never retained.
 * @param[out] result Fresh required two-slot destination, assigned independent numf_free() work
 * owners only on success. The result is sum(z^n/(a+1)_n,n>=0)/a before final public rounding.
 * @param[out] error Fresh required destination for a common absolute component-radius exponent.
 * @return One for enclosed work, zero outside the admitted ordinary binary64 dyadic rectangle
 * or on exhaustion of128 terms, minus one with EINVAL/ENOMEM/EOVERFLOW or a native kernel failure.
 * Shape components have magnitude in[1/8,8], coordinate components in[1/8,4], and both real
 * components are positive. Integer grids propagate recurrence and omitted-tail errors without
 * relying on hardware rounding. Defaults and sources remain unchanged; work requires capture or
 * escape before workspace expiry and independent immutable calls are reentrant. Controlled
 * differential tests inspect the returned radius without gaining access to private storage.
 */
int numc_gamma_inc_series_short(const numr_t *sources, numf_t **result, __int128 *error);

/**
 * @brief Evaluate analytic log-Gamma work on the plane cut along the non-positive real axis.
 * @param real Borrowed materialised finite real coordinate, unchanged and never retained.
 * @param imaginary Borrowed non-zero finite imaginary coordinate, unchanged and never retained.
 * @param working Significant work bits from32 through63872, established by the composing family.
 * @param[out] result Required fresh two-slot destination assigned independent numf_free() work owners
 * only on success, in real/imaginary order. The coordinates may alias each other.
 * @return True on success, false with EINVAL/EDOM/ENOMEM/EOVERFLOW/ERANGE, preserving result.
 * Balanced recurrence products use bounded coarse arguments to select complete phase turns, with
 * separately sector-bounded logarithms as fallback. Stable
 * exponential reflection retains continuous phase without reducing log-Gamma modulo a turn. A sector
 * bound controls the omitted Stirling tail. This is unrounded work: callers retain original sources
 * and their final enclosure or guarded-agreement policy. Nothing escapes a workspace unless captured
 * or explicitly transferred. Defaults and host modes stay unchanged; immutable calls are reentrant.
 */
bool numc_lgamma_work_parts(const numf_t *real, const numf_t *imaginary, size_t working, numf_t **result);

/**
 * @brief Compose analytic log-Gamma work with the existing bounded Gamma absolute-error proof.
 * @param real Borrowed finite materialised real coordinate, unchanged and never retained.
 * @param imaginary Borrowed non-zero finite coordinate under the same lifetime rules.
 * Each coordinate has at most one relative working ulp of capture uncertainty.
 * @param working Significant guarded bits from32 through63872, selected by the composing family.
 * @param[out] result Required fresh two-slot destination assigned independent numf_free() work owners
 * on success, in real/imaginary order; output slots must be distinct from the source pointer objects.
 * @param[out] error Required destination for a common conservative absolute radius exponent2^error.
 * @return One on success, zero outside the bounded rectangle, or minus one with
 * EINVAL/EDOM/ENOMEM/EOVERFLOW/ERANGE. Decline and failure preserve all outputs. Admission requires
 * coordinate magnitudes below256 and imaginary magnitude at least2^-9, retaining slack inside
 * Gamma's existing sector/recurrence proof. Analytic phase turns follow numc_lgamma_work_parts().
 * The caller propagates the radius through its composition and decides final rounding. Work must be
 * captured or escaped before workspace expiry. Defaults, host mode and sources remain unchanged;
 * immutable calls with independently owned destinations are reentrant.
 */
int numc_lgamma_enclosed_work_parts(const numf_t *real, const numf_t *imaginary, size_t working,
                                    numf_t **result, __int128 *error);

/**
 * @brief Compose complex Beta or analytic log-Beta from original real-only argument coordinates.
 * @param sources Borrowed six-element sequence a.real,a.imag,b.real,b.imag,sum.real,sum.imag,
 * unchanged and never retained. The first four coordinates are finite; proved numerator and
 * denominator Gamma poles have already been resolved by the numerical facade.
 * @param sum_known Two-bit mask identifying independently retained original sum coordinates in slots4/5.
 * Unset coordinates are formed with adaptive source captures, without assuming a rounded zero is exact.
 * @param zero_components Two-bit mathematical proof of an exactly zero real/imaginary component of
 * the selected Beta or log-Beta operation. Zero is used when neither component is proved zero.
 * @param conjugate True only when the facade proves b is the original complex conjugate of non-real a.
 * @param reflection True only when the original arguments sum exactly to one; a is genuinely non-real.
 * @param logarithmic Select continuous log-Gamma composition when true, otherwise Beta.
 * @param precision Valid requested significant result budget, no greater than63680 bits.
 * @param[out] bounded Optional destination assigned only after successful publication: true when the
 * accepted result used propagated Gamma radii, false when independent rounded agreement was required.
 * @return Independent numc_free() owner, or NULL with EINVAL/EDOM/ENOMEM/EOVERFLOW/ERANGE.
 * Bounded log-Gamma work retains absolute enclosures. Wider coordinates use independently widened
 * rounded agreement, retaining the experimental policy rather than claiming universal correct rounding.
 * Real-axis Gamma signs are separated from integer logarithmic phase turns. The complete parent
 * escapes private scratch; defaults, host mode and source values remain unchanged. Reentrant calls
 * require immutable original components and independently owned results.
 */
numc_t *numc_beta_parts(const numr_t sources[6], unsigned sum_known, unsigned zero_components,
                        bool conjugate, bool reflection, bool logarithmic, size_t precision, bool *bounded);

/**
 * @brief Evaluate Beta for positive integral real coordinates with exactly opposite imaginary parts.
 * @param sources Borrowed original a.real,a.imag,b.real,b.imag sequence, finite and unchanged.
 * @param first Proved positive integral real part of a, at most8.
 * @param second Proved positive integral real part of b, with first+second at most8.
 * @param zero_components Two-bit mathematical zero proof for the selected value or logarithmic operation.
 * @param logarithmic Select analytic log-Beta rather than its meromorphic value.
 * @param precision Valid final significant budget, subject to guarded work below63,840 bits.
 * @return Independent numc_free() owner, or NULL with EINVAL/EDOM/ENOMEM/EOVERFLOW/ERANGE.
 * The caller proves the non-zero imaginary coordinates are exact opposites. A native sinh identity
 * and short rising products replace Gamma recurrence. Exact zero proofs preserve cancellation;
 * independent widened agreement remains experimental. Sources/defaults/host mode are unchanged,
 * no scratch escapes and independent immutable calls are reentrant.
 */
numc_t *numc_beta_integer_pair(const numr_t sources[4], unsigned first, unsigned second,
                               unsigned zero_components, bool logarithmic, size_t precision);

/** @brief Largest retained order in the bounded convergent log-Gamma coefficient family. */
enum { NUMF_LOGGAMMA_SERIES_MAX_ORDER = 128 };

/**
 * @brief Borrow a correctly rounded immutable zeta(k)/k log-Gamma series coefficient.
 * @param order Integer series order from two through NUMF_LOGGAMMA_SERIES_MAX_ORDER.
 * @param precision Required significant budget through64904 bits; returned generations may be wider.
 * @return Process-lifetime immutable borrower, never freed by the caller, or NULL with
 * EINVAL/ENOMEM/EOVERFLOW/ERANGE or a synchronisation error. Fresh positive reciprocal sums retain
 * an explicit radius before coefficient rounding. Previous generations remain live when precision
 * grows. No caller value, default or host mode changes; immutable reads and publication are synchronised.
 */
const numf_t *numf_loggamma_series_coefficient(unsigned order, size_t precision);

/**
 * @brief Attempt convergent complex Beta work near positive integral real shape coordinates.
 * @param sources Six borrowed original a.real,a.imag,b.real,b.imag,sum.real,sum.imag components;
 * the sum is independently exact, finite and unchanged. Both imaginary arguments are non-zero;
 * their magnitudes must be below 1/64, with enough terms for the guarded geometric-tail budget.
 * @param first Proved positive integral real part of a, at most eight.
 * @param second Proved positive integral real part of b, with first+second at most eight.
 * @param logarithmic Select analytic log-Beta rather than its meromorphic value.
 * @param precision Valid final significant result budget through63680 bits.
 * @param[out] result Fresh required destination assigned an independent numc_free() owner on acceptance.
 * @return One on acceptance, zero outside the small-imaginary or 128-term resources, minus one
 * with EINVAL/ENOMEM/EOVERFLOW/ERANGE on failure. Unequal real parts require same-sign imaginary
 * arguments; the(1,1) pair additionally admits opposite signs with a separated original sum.
 * Factored power differences remove linear Gamma cancellation. Independent widened rounded agreement
 * remains experimental, not a universal rounding certificate. Inputs/defaults/host mode are unchanged,
 * no scratch escapes and immutable calls with independently owned destinations are reentrant.
 */
int numc_beta_near_integers(const numr_t sources[6], unsigned first, unsigned second, bool logarithmic,
                             size_t precision, numc_t **result);

/**
 * @brief Compose real or analytic complex log-Beta at a private guard budget from original shapes.
 * @param a Borrowed finite original shape, unchanged and never retained.
 * @param b Borrowed finite second shape. When both shapes are real, both must be positive.
 * @param precision Supported requested significant guard budget, subject to complex Beta's resource limits.
 * @param[out] proved_zeros Optional proof mask assigned only on success. Bits0/1 prove a zero real/imaginary
 * log-Beta component; bit2 proves that the original shapes are conjugates, independently of logarithmic
 * turns; bit3 records an accepted propagated-radius calculation rather than rounded agreement.
 * @return Independent scoped num_destroy() owner, or invalid with EINVAL/EDOM/ENOMEM/EOVERFLOW/ERANGE.
 * Exact sums, poles, conjugacy and logarithmic turns use the same source-preserving preparation as the
 * public Beta family. No lower-budget shape capture supplies a domain or identity proof. Defaults and
 * host mode are unchanged; independently owned calls with immutable originals are reentrant.
 */
number_t num_logbeta_work(number_t a, number_t b, size_t precision, unsigned *proved_zeros);

/**
 * @brief Attempt an enclosed density near positive real linear shape parameters.
 * @param components Borrowed finite x.real,x.imag,a.real,a.imag,b.real,b.imag sequence, unchanged.
 * @param logarithmic Select analytic log density rather than density.
 * @param precision Valid collective source/result budget, no greater than63808 bits.
 * @param[out] result Required fresh destination assigned an independent numc_free() owner on acceptance.
 * @return One for certified final rounding, zero outside the ordinary dyadic rectangle or when
 * rounding is ambiguous, minus one with EINVAL/ENOMEM/EOVERFLOW/ERANGE on failure. The real shape
 * pair is exactly(1,2) or(2,1); imaginary perturbations are bounded using the analytic logarithmic
 * derivative. Coordinate real magnitude is below4 and imaginary magnitude lies in[1/16,4).
 * Original digits, defaults and host mode remain unchanged; no input is retained and independently
 * owned results are reentrant. Decline leaves the destination unchanged for the general continuation.
 */
int numc_beta_density_near_linear(const numr_t components[6], bool logarithmic, size_t precision,
                                   numc_t **result);

/**
 * @brief Evaluate principal beta density or analytic log density from original finite components.
 * @param components Borrowed six-element x.real,x.imag,a.real,a.imag,b.real,b.imag original sequence,
 * finite, unchanged and never retained. Endpoint limits have already been resolved by the facade.
 * @param shapes Borrowed two-element sequence of the original public a/b handles corresponding to the
 * last four components. Real shapes are positive; non-real shapes use analytic continuation. The
 * original handles remain live through every guard retry.
 * @param logarithmic Select the unreduced sum of principal logarithms minus analytic log-Beta.
 * @param precision Requested final significant budget. Guarded work stays below63,936 bits with real
 * shapes, or63,680 bits when a shape is genuinely non-real.
 * @return Independent numc_free() owner, or NULL with EINVAL/EDOM/ENOMEM/EOVERFLOW/ERANGE.
 * Original components are recaptured for each attempt. A proved conjugate normalisation and exact
 * Re(x)=1/2 establish a real density; the log density retains its normalisation turns. Eligible
 * logarithm and normalisation bounds propagate before final rounding. Other arguments retain
 * experimental widened agreement, not universal rounding certification. No source, default or host
 * mode changes occur; the complete parent escapes scratch and immutable calls are reentrant.
 */
numc_t *numc_beta_density_general(const numr_t components[6], const number_t shapes[2],
                                  bool logarithmic, size_t precision);

/**
 * @brief Evaluate Gamma or analytic log-Gamma from an original non-real Cartesian owner.
 * @param source Borrowed valid genuinely non-real source, unchanged and never retained.
 * @param logarithmic Select analytic log-Gamma when true, otherwise its meromorphic exponential.
 * @param precision Valid requested final significant bits, subject to guarded work below63872 bits.
 * @return Independent numc_free() owner, or NULL with EINVAL/EDOM/ENOMEM/EOVERFLOW/ERANGE.
 * Exact/named coordinates regenerate at every work budget. A bounded higher-precision region uses
 * absolute component error endpoints; other regions require two widened rounded pairs to agree.
 * These experimental policies are independently checked, not a universal rounding certificate. Coefficient caches
 * are immutable, each persistent coordinate remains a separate Numr, no scratch/caller address escapes,
 * defaults and host modes stay unchanged and independent immutable sources are reentrant.
 */
numc_t *numc_gamma(const numc_t *source, bool logarithmic, size_t precision);

/**
 * @brief Refine selected non-real Gamma-family inverse germs through native forward and slope work.
 * @param source Borrowed finite non-real Numr-based complex target, unchanged and never retained.
 * @param selector Zero/one for increasing/decreasing Gamma inverse, two/three for the corresponding
 * log-Gamma inverses, four for increasing factorial inverse, or five/six/seven for digamma,
 * trigamma and tetragamma inverses respectively.
 * @param precision Original requested significant-bit budget, retained in both result components.
 * @return Independent numc_free() owner, or NULL with EINVAL/EDOM/ENOMEM/EOVERFLOW/ERANGE.
 * Every growing work budget recaptures the original target. Log-Gamma's continuous analytic phase,
 * a scaled residual and independently guarded final roundings refine the selected inverse branch.
 * Larger-phase lower log-Gamma and differentiated inverses first use bounded coarse continuation
 * from the appropriate real inverse or its native anchor. Family descriptors directly select the
 * target capture, forward/slope orders and translation; exhausted paths report ERANGE. This
 * experimental policy is not a universal branch or correct-rounding proof.
 * Final precision is bounded by63000 bits and guarded work by63744. No scratch or borrowed source
 * escapes; defaults and host mode stay unchanged. Independent immutable inputs are reentrant.
 */
numc_t *numc_gamma_inverse(const numc_t *source, unsigned selector, size_t precision);

/**
 * @brief Evaluate a native Cartesian derivative of digamma from original independently typed coordinates.
 * @param source Borrowed genuinely non-real finite owner, unchanged and never retained.
 * @param order Unsigned derivative order, with zero selecting digamma; exhausted work reports ERANGE.
 * @param precision Valid requested significant bits through 63648; refinement may exhaust guarded resources.
 * @return Independent numc_free() owner, or NULL with EINVAL/EDOM/ENOMEM/EOVERFLOW/ERANGE. A zero imaginary
 * source is outside this entry's contract; public real containers retain their established real kernels.
 * Original real-plus-integer offsets are formed before capture, preserving small pole distances. Trial
 * real coordinates lie at or above -256 with finite binary64 coarse magnitudes. Positive values beyond
 * the working boundary need no recurrence shifts; all magnitudes and tails retain native coordinates.
 * Guarded work is bounded by63840 bits. Native differentiated
 * coefficients and separate Euler--Maclaurin component bounds control truncation. Work through63840 bits,
 * at most16384 recurrence terms and32768 tail terms, with contribution-component exponents within32 bits,
 * uses a common normwise absolute radius before endpoint rounding. Digamma's sufficiently small
 * transverse sector instead retains independent real and imaginary radii, including direct offsets
 * across negative poles. Other work requires two independently widened final pairs to agree; this
 * experimental policy is not a universal rounding certificate.
 * No scratch escapes, defaults and host mode remain unchanged, and immutable calls are reentrant.
 */
numc_t *numc_polygamma(const numc_t *source, unsigned order, size_t precision);

/**
 * @brief Enclose a real beta density or log density from three original real-only components.
 * @param sources Three borrowed valid original components in x, a, b order, unchanged and never retained.
 * The coordinate must satisfy0<x<1 and both shapes must be positive. Exact endpoint complements remain
 * exact during capture; ordinary floating components retain all stored bits and named values regenerate.
 * @param logarithmic True for the combined logarithmic density, false for its positive exponential.
 * @param precision Valid requested significant bits, currently at most63680 subject to guarded work limits.
 * @return Independent nearest-even owner released with numf_free(), or NULL with EINVAL/EDOM/ENOMEM/
 * EOVERFLOW/ERANGE. Uniform and bounded positive integer-shape polynomials retain exact midpoint/zero
 * identities. The caller handles support endpoints, wider exact identities and Cartesian continuation.
 * No work or caller address escapes;
 * original values, host modes and defaults stay unchanged, and independent immutable calls are reentrant.
 */
numf_t *numf_beta_density(const numr_t sources[3], bool logarithmic, size_t precision);

/**
 * @brief Evaluate a beta density's principal non-real-coordinate continuation with positive real shapes.
 * @param source Borrowed live genuinely non-real Cartesian coordinate, unchanged and never retained.
 * @param shapes Two borrowed original positive real shapes in a, b order, unchanged and never retained.
 * @param logarithmic Select the analytic sum of logarithms instead of its exponential when true.
 * @param precision Valid final significant bits, subject to guarded work below63,936 bits.
 * @return Independent numc_free() owner, or NULL with EINVAL/EDOM/ENOMEM/EOVERFLOW/ERANGE. Original
 * exact/named coordinates regenerate on refinement. Native Cartesian logarithms and real log-Beta work
 * share one workspace; successive rounded agreement is experimental, not a universal certificate.
 * Uniform shapes return exact floating one or zero with a zero imaginary part. No caller/scratch
 * storage escapes; defaults and host modes stay unchanged and immutable independent calls are reentrant.
 */
numc_t *numc_beta_density(const numc_t *source, const numr_t shapes[2], bool logarithmic, size_t precision);

/**
 * @brief Evaluate the real order-two Clausen function from an original finite real component.
 * @param source Borrowed live original real component, unchanged and never retained. Exact and named
 * inputs regenerate during refinement; ordinary floating inputs retain their complete stored value.
 * @param precision Final significant-bit precision from one through63808, subject to guarded work limits.
 * @return Independent nearest-even finite owner released with numf_free(), or NULL with EINVAL/EDOM/
 * ENOMEM/EOVERFLOW/ERANGE. Either signed zero survives. Named pi and twice pi are exact zeros; ordinary
 * rounded snapshots are reduced numerically. Enclosed origin/endpoint expansions and range reduction
 * leave defaults and host modes unchanged. Work escapes its temporary region before return; independent
 * immutable calls are reentrant. Non-real continuation belongs to the containing Numc family.
 */
numf_t *numf_clausen2(const numr_t *source, size_t precision);

/**
 * @brief Enclose the increasing real inverse of the order-two Clausen function.
 * @param source Borrowed finite real target, unchanged and never retained; exact/named values regenerate.
 * @param precision Valid requested significant bits, currently at most63680 subject to guarded work.
 * @return Independent nearest-even numf_free() owner on the branch[0,pi/3], or NULL with EINVAL/EDOM/
 * ENOMEM/EOVERFLOW/ERANGE. Targets must lie between zero and the trueCl2(pi/3) maximum. Both zero
 * signs select positive zero. Original-target maximum separation and forward residual/root enclosures
 * establish acceptance; trial convergence alone does not. Near the stationary maximum the native
 * curvature and derivative bounds enlarge work as necessary. Nothing mutable or temporary escapes;
 * source/default precision and host modes stay unchanged, and immutable independent calls are reentrant.
 */
numf_t *numf_clausen2_inverse(const numr_t *source, size_t precision);

/**
 * @brief Share an original real angle's guarded periodic reduction with the Clausen family.
 * @param source Borrowed valid original real component, unchanged and never retained.
 * @param working Valid significant work budget of at least64 and below64000 bits, validated by the caller.
 * @param[out] reduced Required destination recording whether absolute range-reduction uncertainty applies.
 * It may be assigned before a later allocation/range failure and is meaningful only on success.
 * @return Independent numf_free() owner in the centred period, or NULL with ENOMEM/EOVERFLOW or a capture
 * failure. Extra positive-exponent bits protect the source and period. Reduced values have absolute
 * capture/reduction error below2^(-working-8); unreduced values retain one relative capture ulp.
 * Near an integer turn callers must retain this radius rather than infer an exact zero. Named pi
 * identities are classified separately. Defaults and host modes stay unchanged; immutable calls are reentrant.
 */
numf_t *numf_clausen_reduce(const numr_t *source, size_t working, bool *reduced);

/**
 * @brief Borrow native positive Bernoulli-derived rows shared by real and complex Clausen work.
 * @param precision Coefficient precision from32 through64000, validated by the owning family.
 * @param count Positive required row count, at most22000, validated by the owning family.
 * @param endpoint Select a_n*(4^n-1) when true, otherwise a_n=abs(B_(2n))/(2n*(2n+1)!).
 * @return Borrowed immutable array of at least count rows starting at n=1, or NULL with ENOMEM/
 * EOVERFLOW or an underlying coefficient error. Never mutate or free the array or its elements.
 * Each generation survives for process lifetime. Precision and degree growth are independently
 * indexed; publication is synchronised and no source, temporary owner or mutable address escapes.
 * Defaults and host modes stay unchanged; independent immutable consumers are reentrant.
 */
const numf_t *const *numf_clausen_coefficients(size_t precision, size_t count, bool endpoint);

/**
 * @brief Borrow native normalised Clausen coefficients on the shared126-fractional-bit grid.
 * @param endpoint Select coefficients a_n*(2*pi)^(2n)*(1-4^-n) when true, otherwise a_n*(2*pi)^(2n).
 * @param[out] count Required destination assigned the positive immutable row count only on success.
 * @return Borrowed process-lifetime array starting at n=1, or NULL with EINVAL/ENOMEM/EOVERFLOW or an
 * underlying coefficient error. Do not free or mutate it. Native224-bit Bernoulli construction bounds
 * each grid coefficient error below two units. The caller proves its reduced polynomial tail and
 * propagates arithmetic/source errors. Publication is synchronised, defaults and host modes remain
 * unchanged, no temporary owner escapes, and immutable consumers are reentrant.
 */
const unsigned __int128 *numf_clausen_grid_coefficients(bool endpoint, size_t *count);

/**
 * @brief Borrow normalised native Clausen coefficients on the160-fractional-bit work grid.
 * @param endpoint Select a_n*(2*pi)^(2n)*(1-4^-n) when true, otherwise a_n*(2*pi)^(2n).
 * @param[out] count Required destination assigned the positive row count only on success.
 * @return Borrowed process-lifetime array of three least-significant-first words per row, starting
 * at n=1; NULL reports EINVAL/ENOMEM/EOVERFLOW or a coefficient error. Never mutate or free the rows.
 * The126-bit and160-bit arrays share one synchronised native224-bit Bernoulli construction. Each
 * coefficient's error is below two grid units; consumers supply tail and arithmetic enclosures.
 * No scratch or mutable address escapes, controls/defaults stay unchanged and immutable reads are reentrant.
 */
const uint64_t (*numf_clausen_wide_coefficients(bool endpoint, size_t *count))[3];

/**
 * @brief Evaluate principal non-real order-two Clausen continuation over two original real components.
 * @param source Borrowed live non-real Cartesian owner, unchanged and never retained.
 * @param precision Valid requested significant bits, subject to guarded work below64000 bits.
 * @return Independent numc_free() owner, or NULL with EINVAL/EDOM/ENOMEM/EOVERFLOW/ERANGE. Vertical cuts
 * at Re(z)=2*k*pi are excluded; named pi retains its structurally zero real output. Bernoulli disks
 * and an exponentially reduced dilogarithm retain separate component enclosures before final rounding.
 * Exact/named sources regenerate on refinement. Defaults and host modes stay unchanged; immutable
 * calls are reentrant. Persistent components remain independent Numr values and no scratch escapes.
 */
numc_t *numc_clausen2(const numc_t *source, size_t precision);

/**
 * @brief Attempt a residual-enclosed inverse Clausen continuation in the positive-real target region.
 * @param source Borrowed live non-real Cartesian target with positive real coordinate, unchanged and
 * never retained; exact/named coordinates regenerate during refinement and conjugates reflect exactly.
 * @param precision Valid requested significant bits, currently at most63648 subject to guarded work limits.
 * @return Independent numc_free() owner, or NULL with EINVAL/EDOM/ENOMEM/EOVERFLOW/ERANGE. Acceptance
 * proves existence inside the injective upper strip0<Re(z)<pi and reflects its lower conjugate. Trial
 * convergence does not establish acceptance. The enclosing public facade retains explicit image/work
 * limits; exhaustive resource/domain qualification remains open and an uncertified trial never escapes. Each
 * persistent coordinate remains an independent Numr; no temporary address escapes, source/default
 * precision and host modes remain unchanged, and independent immutable calls are reentrant.
 */
numc_t *numc_clausen2_inverse(const numc_t *source, size_t precision);

/**
 * @brief Read an exactly integral real-valued handle within the C-int range.
 * @param source Borrowed valid integer, integer-valued finite float or real-axis complex handle, unchanged.
 * @param[out] result Required destination, assigned only after validation and never retained.
 * @return True on exact conversion; false with EINVAL for invalid handles/destinations or EDOM for
 * non-integral, non-real or out-of-range values. The int range is exactly representable in binary64
 * on supported targets, allowing bounded finite fallback without intermediate owning floor results.
 * Named non-integral constants are rejected by the ordinary integer predicate. Inputs and defaults
 * remain unchanged, no owning floor result is created, and disjoint immutable calls are reentrant.
 */
bool num_int_argument(number_t source, int *result);

/**
 * @brief Attempt a private reduced real dilogarithm with an explicit final error enclosure.
 * @param source Borrowed original real component, unchanged and never retained. Exact zero retains
 * its sign. The current non-zero capture admission is -1 <= x <= 1/2; capture uncertainty is included
 * in absolute or normalised relative enclosures. Ordinary tiny dyadics also use a proved infinitesimal
 * tail to resolve exact midpoint inputs without expanding an astronomically small correction.
 * @param precision Valid non-zero final significant-bit budget; guarded work is limited below 65536 bits.
 * @return Independent numf_free() owner, or NULL with EINVAL/EDOM/ENOMEM/EOVERFLOW/ERANGE. Original
 * exact and named values regenerate on wider retries; source precision/defaults and host mode remain
 * unchanged. Enclosure endpoint agreement or a proved infinitesimal-tail boundary decision is required.
 * Cache generations are immutable
 * and retain process lifetime; result storage escapes temporary work. Separate immutable calls are
 * reentrant. This unfinished germ is not a public dilogarithm or general complex continuation.
 */
numf_t *numf_dilog_germ(const numr_t *source, size_t precision);

/**
 * @brief Supply enclosed short real dilogarithm work without prematurely rounding an inner germ.
 * @param source Borrowed finite capture of an original real operand, unchanged and never retained.
 * At least160 capture bits are required for a non-exact source; its magnitude must not exceed1/2.
 * @param[out] result Required fresh destination assigned a numf_free() work owner only on success.
 * @param[out] radius Required destination assigned e such that the exact captured-source value
 * differs from the work by less than2^e. The caller also propagates any original capture error.
 * @return One for enclosed work, zero outside the short region, minus one with EINVAL/ENOMEM/EOVERFLOW.
 * Destinations remain unchanged on failure/decline. Source, defaults and host mode remain unchanged;
 * work follows the calling workspace and must be captured or escaped before that region expires.
 * Immutable reciprocal-square rows are initialised once by native integer division; disjoint calls are reentrant.
 */
int numf_dilog_short_work(const numf_t *source, numf_t **result, __int128 *radius);

/**
 * @brief Attempt separately enclosed components of Li2(i*y) for a very small original real ordinate.
 * @param source Required borrowed non-zero finite real ordinate, unchanged and never retained.
 * @param precision Valid requested significant precision for both final components.
 * @param[out] real Required destination assigned a fresh numf_free() owner only on acceptance.
 * @param[out] imaginary Required distinct destination assigned a fresh owner only on acceptance.
 * @return One for independently enclosed nearest-even components, zero for other source sizes or
 * unresolved rounding, or minus one with EINVAL/ENOMEM/EOVERFLOW or a kernel error. Both destinations
 * remain unchanged on decline/failure. Real and imaginary tails have separate quadratic/linear scales;
 * exact original dyadics can resolve halfway cases through proved one-sided infinitesimal tails.
 * Captures regenerate on wider retries below64000 working bits. No source/default/host-mode mutation
 * occurs. Work follows the calling workspace; capture or escape the owners before that region expires.
 * Independent immutable sources and distinct destinations permit reentrant calls.
 */
int numf_dilog_imaginary_parts(const numr_t *source, size_t precision, numf_t **real, numf_t **imaginary);

/**
 * @brief Enclose tiny imaginary-axis inverse dilogarithm components from their original ordinate.
 * @param source Required borrowed non-zero finite real ordinate, unchanged and never retained.
 * @param precision Valid final significant precision for each component, with bounded work below64000 bits.
 * @param[out] real Required fresh destination assigned a numf_free() owner only on acceptance.
 * @param[out] imaginary Required distinct fresh destination assigned an independent owner on acceptance.
 * @return One for certified nearest-even components, zero outside the tiny region or for unresolved
 * rounding, minus one with EINVAL/ENOMEM/EOVERFLOW or a kernel error. Destinations stay unchanged
 * on decline/failure. Quadratic/linear leading terms retain separate quartic/cubic tail bounds;
 * exact original dyadics resolve halfway decisions using proved strictly negative magnitude tails.
 * Original captures regenerate on retries. Source precision, defaults and host mode stay unchanged.
 * Work follows the caller's workspace and must be captured or escaped before that region expires;
 * separate immutable sources and distinct destinations permit reentrant calls.
 */
int numf_dilog_inverse_imaginary_parts(const numr_t *source, size_t precision, numf_t **real, numf_t **imaginary);

/**
 * @brief Resolve tiny inverse dilogarithm midpoints from original dyadic Cartesian components.
 * @param real_source Required borrowed original real component, unchanged and never retained.
 * @param imaginary_source Required borrowed original imaginary component, unchanged and never retained.
 * @param precision Valid requested significant-bit precision for both returned components.
 * @param[out] real Required fresh destination assigned a numf_free() owner only on acceptance.
 * @param[out] imaginary Required distinct fresh destination assigned an independent owner on acceptance.
 * @return One for independently proved nearest-even results, zero for other source geometry, non-dyadic
 * values or unresolved bounds, minus one with EINVAL/ENOMEM/EOVERFLOW or a native capture error.
 * Both original magnitudes must be non-zero and below2^-16, with at most65024 exact significand
 * bits each. Factored quadratic/cubic corrections, explicit work errors and component Cauchy
 * remainders prove the side of every accepted midpoint. Ambiguous correction signs decline;
 * no rounded working capture establishes equality. Destinations stay unchanged on decline/failure.
 * Source/default precision and host mode stay unchanged. Work follows the caller's workspace and
 * must be captured or escaped before that region expires. Immutable sources permit reentrant calls.
 */
int numf_dilog_inverse_small_parts(const numr_t *real_source, const numr_t *imaginary_source,
                                   size_t precision, numf_t **real, numf_t **imaginary);

/**
 * @brief Prove that an ordinary finite source is already the rounded dilogarithm at its stored precision.
 * @param source Borrowed live finite owner, unchanged and never retained; named identities decline.
 * @return True for signed zero or when the positive Li2 tail is below one quarter of a stored ulp,
 * false otherwise or for NULL. A non-zero significand must fit its advertised precision; no result,
 * allocation, default change or host arithmetic occurs. Invalid views can set EINVAL. Public dispatch
 * may clone a proven source through its existing concrete lifetime policy. Independent reads are reentrant.
 */
bool numf_dilog_preserves_source(const numf_t *source);

/**
 * @brief Evaluate the real projection of the principal dilogarithm on finite real sources.
 * @param source Borrowed original real component, unchanged and never retained. Exact reflection
 * offsets are formed before capture; ordinary floats retain all stored bits and named values regenerate.
 * @param precision Valid non-zero final significant-bit budget; guarded continuation stays below 64000 bits.
 * @return Independent owner released with numf_free(), or NULL with EINVAL/ENOMEM/EOVERFLOW/ERANGE
 * or a native kernel error. Zero retains its sign. For source values above one this returns only
 * the real part; the containing complex facade must supply the imaginary branch-cut contribution.
 * Absolute enclosures include source capture, reduction, logarithmic work, constants and inner-germ
 * rounding. Endpoint agreement decides acceptance. Defaults, source precision and host mode remain
 * unchanged; successful work escapes temporary regions. Independent immutable calls are reentrant.
 */
numf_t *numf_dilog_real(const numr_t *source, size_t precision);

/**
 * @brief Evaluate the selected real inverse of Li2 on its increasing branch ending at one.
 * @param source Required borrowed original finite real target below pi*pi/6, unchanged and never retained.
 * @param precision Valid final significant-bit precision; refinement stays below64000 working bits.
 * @return Fresh numf_free() owner, or NULL with EINVAL/EDOM/ENOMEM/EOVERFLOW/ERANGE. Exact tiny
 * dyadics retain one-sided inverse-tail rounding; other targets regenerate during staged Newton work.
 * An enclosed forward residual and explicit derivative lower bounds certify final nearest-even
 * rounding. Zero retains its sign. No source/default/host-mode mutation occurs. Work escapes its
 * private workspace; independent immutable sources permit reentrant calls. Complex continuation
 * is outside this real-only facility, and unresolved work limits remain explicit failures.
 */
numf_t *numf_dilog_inverse(const numr_t *source, size_t precision);

/**
 * @brief Enclose the selected non-real inverse Li2 germ through the origin.
 * @param source Required borrowed non-real Numc value, unchanged and never retained. Each component
 * retains its original exact, ordinary or named source policy. Targets with L1 norm at most1/4 lie
 * within the admitted local neighbourhood; more distant targets are currently unsupported.
 * @param precision Valid requested significant precision for each final component, below bounded work limits.
 * @return Independent numc_free() owner, or NULL with EINVAL/EDOM/ENOMEM/EOVERFLOW/ERANGE. Rouche
 * isolates the local root; a derivative bound converts an independently enclosed forward residual
 * into component rounding bounds. Trial convergence never accepts a result. Unresolved cancellation
 * or work beyond64000 bits fails explicitly. Defaults, original precision and host mode stay unchanged.
 * Successful storage contains two independent Numr components and outlives private scratch.
 * Immutable source values permit reentrant calls; this entry does not handle real-axis zero policy.
 */
numc_t *numc_dilog_inverse(const numc_t *source, size_t precision);

/**
 * @brief Enclose local complex dilogarithm work without rounding either coordinate to final precision.
 * @param real Required borrowed finite stored real coordinate, unchanged and never retained.
 * @param imaginary Required borrowed finite stored imaginary coordinate, unchanged and never retained.
 * @param working Work precision from64 to65000 bits. At most106 selects a126-bit integer grid
 * for stored coordinate magnitudes at most1/8. Wider work retains32 additional capture bits.
 * @param[out] out_real Required fresh destination assigned a numf_free() work owner on success.
 * @param[out] out_imaginary Required distinct destination assigned a fresh work owner on success.
 * @param[out] radius Required destination assigned e bounding each exact stored-input component
 * error by2^e. Small-input logarithmic work retains the input norm in this bound; the fixed integer
 * grid retains its absolute radius. Original-source capture errors beyond stored inputs belong to the caller.
 * @return One for enclosed work, zero outside the local region, minus one with EINVAL/ENOMEM or a
 * native kernel error. Destinations remain unchanged on decline/failure. For wider work, squared norm
 * at most1/4 guarantees admission; a padded check permits squared norm through9/32. The bounded logarithmic
 * germ is shared with ordinary forward evaluation. Defaults and host mode stay unchanged; work
 * follows the caller's workspace and must be captured or escaped before that region expires.
 * Immutable coefficients have process lifetime; disjoint immutable calls permit reentrant use.
 */
int numc_dilog_work_parts(const numf_t *real, const numf_t *imaginary, size_t working,
                         numf_t **out_real, numf_t **out_imaginary, __int128 *radius);

/**
 * @brief Evaluate the existing finite real dilogarithm projection and classify its original cut.
 * @param source Borrowed original finite real coordinate, unchanged and never retained.
 * @param precision Valid final significant-bit budget, subject to numf_dilog_real() working limits.
 * @param[out] cut Required destination assigned true exactly when the original source exceeds one.
 * @return Independent numf_free() owner, or NULL with EINVAL/EDOM/ENOMEM/EOVERFLOW/ERANGE; cut is
 * unchanged on failure. Germs and the exact unit endpoint share their established numerical paths.
 * Reflection retains the original difference from one; named capture uncertainty must separate
 * before its sign is accepted. No duplicate projection, source/default mutation or host-mode change
 * occurs. The owner escapes private scratch and immutable sources permit independent calls.
 */
numf_t *numf_dilog_real_with_cut(const numr_t *source, size_t precision, bool *cut);

/**
 * @brief Borrow immutable native Bernoulli coefficients for real or complex dilogarithm work.
 * @param precision Significant coefficient budget from32 through64000 bits.
 * @param count Number of required coefficients, from one through22000.
 * @return Borrowed array of at least count immutable values B_(2k)/(2k+1)!, starting at k=1,
 * or NULL with EINVAL/ENOMEM/EOVERFLOW. Never free or mutate the array or its values. Each generation
 * remains valid for process lifetime; later requests can grow precision and count independently.
 * Native integer division and the shared Stirling source generate the values. Publication is synchronised,
 * independent immutable consumers are reentrant, and no caller source/default or host mode changes.
 */
const numf_t *const *numf_dilog_coefficients(size_t precision, size_t count);

/**
 * @brief Multiply two bounded unsigned values on a 126-fractional-bit grid.
 * @param left First exact unsigned grid magnitude, passed by value and never retained.
 * @param right Second magnitude; the scaled product must fit unsigned 128-bit storage.
 * @return floor(left*right/2^126), without allocation, retained storage, errno/default changes or
 * host floating arithmetic. The caller supplies the numerical error policy. Calls are reentrant.
 */
unsigned __int128 numf_grid_product_126(unsigned __int128 left, unsigned __int128 right);

/**
 * @brief Import the magnitude of a validated finite view onto an unsigned 126-fractional-bit grid.
 * @param source Borrowed canonical finite view, unchanged and never retained. Its sign is ignored.
 * @param[out] value Required destination assigned floor(abs(source)*2^126) only on success.
 * @return True on success; false with EINVAL/EOVERFLOW or an integer-kernel error, leaving the
 * destination unchanged. Magnitudes at least four do not fit and are rejected before writing scratch.
 * Zero imports as zero. Four automatic scratch words cover the bounded shift; no owner, default or
 * host-mode change occurs. Immutable views and distinct output destinations permit reentrant calls.
 */
bool numf_grid_magnitude_126(const numf_view_t *source, unsigned __int128 *value);

/**
 * @brief Import a finite magnitude onto a160-fractional-bit three-word work grid.
 * @param source Borrowed canonical finite view, unchanged and never retained; sign is ignored.
 * @param[out] value Required three writable least-significant-first words, assigned only on success.
 * @return True on exact floor(abs(source)*2^160) capture; false with EINVAL/EOVERFLOW or an integer
 * kernel error leaves the destination unchanged. Magnitudes below four, including zero, are supported.
 * Four automatic words contain shifting; no source/scratch address escapes, controls/defaults remain
 * unchanged and independent immutable calls with distinct destinations are reentrant.
 */
bool numf_grid_magnitude_160(const numf_view_t *source, uint64_t value[3]);

/**
 * @brief Multiply two validated unsigned three-word160-grid magnitudes exactly before truncation.
 * @param[out] output Required three writable result words; may alias either input.
 * @param left Borrowed three readable least-significant-first words, never retained or modified otherwise.
 * @param right Borrowed three readable words under the same lifetime; may equal left for a square.
 * @return True after floor(left*right/2^160) extraction, or false with an integer-kernel error and
 * unchanged output. The caller proves the shifted result fits three words and supplies its error
 * policy. Bounded scratch is automatic; no allocation, default/host-mode changes or retained storage
 * occur. Independent immutable calls and separate writable destinations permit reentrant use.
 */
bool numf_grid_product_160(uint64_t output[3], const uint64_t left[3], const uint64_t right[3]);

/**
 * @brief Attempt a private principal dilogarithm for finite non-real complex sources.
 * @param source Borrowed live complex owner with a non-zero imaginary component, unchanged and not retained.
 * Exact and named coordinates regenerate before each guarded retry; no coordinate16 restriction applies.
 * @param precision Valid requested significant precision for each final component.
 * @return Independent owner released with numc_free(), or NULL with EINVAL/EDOM/ENOMEM/EOVERFLOW/ERANGE.
 * Reciprocal/reflection reductions share the real family's native Bernoulli coefficients. Separate
 * absolute enclosures include logarithmic reconstruction magnitudes and decide nearest-even component
 * rounding; work is limited below65536 bits. A bounded reciprocal tail can bypass an irrelevant inner series.
 * Near the negative axis, independent real-centre rounding and a linear imaginary term use explicit
 * quadratic/cubic tail bounds instead of the common series radius. Unit-disk bounds also cover positive
 * small real centres; separately enclosed small-imaginary components preserve their different scales.
 * Unresolved cancellation and unsupported domains fail rather than publish an uncertified result.
 * The result escapes private scratch; sources, defaults and host mode remain unchanged. Immutable
 * sources permit reentrant calls. The public dilogarithm owns scalar/axis dispatch around this work facility.
 */
numc_t *numc_dilog(const numc_t *source, size_t precision);

/**
 * @brief Complete an enclosed real dilogarithm projection on a selected side of its positive cut.
 * @param source Borrowed original finite real coordinate strictly above one, unchanged and never retained.
 * @param real Borrowed independently rounded Li2 real projection at precision, unchanged and not consumed.
 * @param lower True for the negative imaginary coordinate -pi*log(source), false for the positive side.
 * @param precision Valid final significant-bit budget for both materialised components.
 * @return Independent numc_free() owner, or NULL with EINVAL/EDOM/ENOMEM/EOVERFLOW/ERANGE.
 * The original difference source-1 is formed before stable log1p, preserving tiny exact/dyadic offsets.
 * Named sources regenerate and carry a separate relative capture allowance. An explicit enclosure
 * decides imaginary rounding without recomputing the real projection. The result captures both
 * components before scratch expires; callers still release real themselves. No source/default or
 * host-mode change occurs, and disjoint immutable requests permit independent calls.
 */
numc_t *numc_dilog_cut(const numr_t *source, const numf_t *real, bool lower, size_t precision);

/**
 * @brief Evaluate the complex principal Lambert germ on a bounded non-axis source rectangle.
 * @param real Borrowed non-zero real coordinate with magnitude at most one eighth, unchanged.
 * @param imaginary Borrowed non-zero imaginary coordinate with the same bound, unchanged and not retained.
 * @param precision Valid non-zero significant output budget, unchanged with the caller's defaults.
 * @return Independent numc_free() owner, or NULL with EINVAL/EDOM/ENOMEM/EOVERFLOW/ERANGE.
 * Original exact and named coordinates regenerate on retries. The unique principal root follows
 * from a Rouche disk; a positive-real-derivative bound for w-z*exp(-w) encloses each final component.
 * Axes, wider sources and other branches use the selected-branch frontend. Guarded work
 * may decline unresolved finite inputs. No scratch escapes, host mode and inputs
 * remain unchanged, and independent immutable calls are reentrant. This is not a public entry point.
 */
numc_t *numc_lambert_principal(const numr_t *real, const numr_t *imaginary, size_t precision);

/**
 * @brief Evaluate a private selected Lambert branch using a local root disk and quadrant phase windows.
 * @param real Borrowed finite original real coordinate, unchanged and never retained.
 * @param imaginary Borrowed finite original imaginary coordinate, unchanged and not retained.
 * @param branch Signed integer phase label, unchanged. The target must be non-zero.
 * @param precision Valid non-zero output significant-bit budget, unchanged with caller defaults.
 * @return Independent numc_free() owner, or NULL with EINVAL/EDOM/ENOMEM/EOVERFLOW/ERANGE or a stopped
 * computation error. Rejects unresolved trial seeds or root disks crossing coordinate axes or phase-window
 * endpoints. Phase endpoints refine beyond128 bits when required; disk radius must be below2^-40
 * and endpoint coefficients must fit long. Mathematically real roots use a separate frontend route.
 * Logarithmic seeds retain exponents beyond binary64. No reference engine supplies digits.
 * Scratch does not escape, host mode and sources remain unchanged,
 * and disjoint immutable calls are reentrant. The public API remains number-t.h.
 */
numc_t *numc_lambert_branch(const numr_t *real, const numr_t *imaginary, int branch, size_t precision);

/**
 * @brief Evaluate a native real Lambert branch away from the exact symbolic branch point.
 * @param source Borrowed original real-only finite input, unchanged and never retained.
 * @param lower False selects W0 on [-1/e,infinity); true selects W-1 on [-1/e,0).
 * @param precision Valid non-zero significant result budget, unchanged with caller defaults.
 * @return Independent numf_free() owner, or NULL with EINVAL/EDOM/ENOMEM/EOVERFLOW/ERANGE.
 * Original exact and named inputs regenerate during progressive work. The exact named -1/e identity
 * is handled by the containing representation dispatcher; unresolved branch distances decline here.
 * Explicit forward and derivative bounds certify rounding. Guarded work is limited to65536 bits;
 * exponential exponent limits also apply. Zero on W0 is finite; non-finite/complex branches are separate.
 * Final storage escapes scratch; independent immutable calls are reentrant and retain host mode.
 */
numf_t *numf_lambert_w(const numr_t *source, bool lower, size_t precision);

/**
 * @brief Try native bounded short Li interpolation from original-source captures.
 * @param source Borrowed positive scalar captured at160 or more bits, unchanged and never retained.
 * @param logarithm Borrowed128-bit Log(source) with error below one relative128-bit ulp.
 * @param precision Valid final precision; budgets above106 bits are declined.
 * @param[out] result Receives an independent numf_free() owner only on acceptance.
 * @return One for certified rounding, zero outside the region or for ambiguous endpoints, minus one
 * for EINVAL/ENOMEM/EOVERFLOW failures. Captures must describe the same original argument. Workspace
 * results must be captured or escaped before their region expires. Defaults and host mode are unchanged;
 * disjoint immutable calls are reentrant and approximation data has immutable static lifetime.
 */
int numf_logint_short_work(const numf_t *source, const numf_t *logarithm, size_t precision, numf_t **result);

/**
 * @brief Try certified128-bit Log(original) using bounded native integer-grid work.
 * @param original Borrowed live positive real-only source, unchanged and never retained.
 * @param[out] result Receives an independent numf_free() owner only on acceptance.
 * @return One for certified nearest-even rounding, zero outside the bounded region or for ambiguous
 * endpoints, minus one with EINVAL/ENOMEM/EOVERFLOW. The source's exponent is bounded by2048 and
 * logarithm magnitudes below2^-17 decline; other ambiguous endpoints also decline. The fixed absolute
 * radius remains2^-146. Native constants may grow without invalidating old views.
 * Workspace results require capture or escape before region expiry; defaults and host mode are
 * unchanged. Independent immutable sources and separately owned results permit reentrant calls.
 */
int numf_log_short_capture(const numr_t *original, numf_t **result);

/**
 * @brief Supply native short logarithm work with an explicit absolute error radius.
 * @param original Borrowed live positive real-only source, unchanged and never retained.
 * @param[out] result Required fresh destination assigned an independent numf_free() work owner on success.
 * @param[out] radius Required destination receiving e such that the exact logarithm differs by less than2^e.
 * @return One for an enclosed126-grid approximation, zero outside the exponent2048 region, minus one
 * with EINVAL/ENOMEM/EOVERFLOW. Destinations are unchanged on decline/failure. The shared anchor and
 * atanh engine uses two-word products and native generated constants; this is not final128-bit rounding.
 * Callers must propagate radius and capture or escape work before a surrounding workspace expires.
 * Sources, defaults and host mode remain unchanged; disjoint immutable calls are reentrant.
 */
int numf_log_short_work(const numr_t *original, numf_t **result, __int128 *radius);

/**
 * @brief Caller-owned fixed-grid logarithm work, independent of any finite owner's representation.
 * The value is the signed magnitude words times2^scale; radius is an absolute error exponent.
 * All words are copied, so the record retains no source or workspace address and needs no release.
 */
typedef struct _numf_log_grid_t {
    uint64_t words[3]; /**< Complete least-significant-first grid magnitude, including zero padding. */
    size_t count; /**< Significant magnitude length, from zero through three. */
    int64_t scale; /**< Binary scale shared by every magnitude word. */
    __int128 radius; /**< Exact logarithm differs from the recorded work by less than2^radius. */
    bool negative; /**< Separate sign of the grid magnitude. */
} numf_log_grid_t;

/**
 * @brief Copy enclosed126-grid logarithm work without creating a floating owner.
 * @param original Borrowed positive real source within numf_log_short_work() limits, unchanged and not retained.
 * @param[out] result Required caller-owned record assigned only after successful evaluation.
 * @return One for an enclosed approximation, zero outside the region, minus one with
 * EINVAL/ENOMEM/EOVERFLOW. Result is unchanged on decline/failure. The same native anchor engine
 * supplies both word work and correctly rounded128-bit captures; no source/default/host-mode change
 * occurs. The caller propagates radius before final rounding. Disjoint immutable calls are reentrant.
 */
int numf_log_short_grid(const numr_t *original, numf_log_grid_t *result);

/**
 * @brief Evaluate real principal-value Ei while recapturing the original scalar on wider retries.
 * @param source Borrowed valid real-only value, unchanged and never retained.
 * @param precision Valid requested significant binary precision, unchanged.
 * @return Independent numf_free() owner, or NULL with EINVAL/ENOMEM/EOVERFLOW/ERANGE. Native work
 * intervals decide final rounding; series/asymptotic argument and work limits can reject finite
 * values. Exact fractions and named constants regenerate before each retry. No default or host-mode
 * change occurs; the final owner escapes the private temporary workspace and immutable calls are reentrant.
 */
numf_t *numf_expint(const numr_t *source, size_t precision);

/**
 * @brief Evaluate real E1 principal values through shared original-source Ei refinement.
 * @param source Borrowed non-zero valid real-only source, unchanged and never retained.
 * @param precision Valid final significant binary precision, unchanged.
 * @return Independent numf_free() owner, or NULL with EINVAL/ENOMEM/EOVERFLOW/ERANGE. Positive
 * short calls try bounded native moment interpolation; wider work preserves every original exact
 * or named source before reversing the argument and result signs. Real negative arguments retain
 * their real principal value. The final owner escapes its workspace; no source/default/host-mode
 * change occurs and immutable calls with independent results are reentrant.
 */
numf_t *numf_expint_e1(const numr_t *source, size_t precision);

/**
 * @brief Invert real Ei or positive-target E1 through progressive residual-enclosed native work.
 * @param source Borrowed valid finite real-only target, unchanged and never retained.
 * @param complement False selects the positive Ei root; true selects E1 and requires source>0.
 * @param precision Valid significant result budget, unchanged.
 * @return Independent numf_free() owner, or NULL with EINVAL/EDOM/ENOMEM/EOVERFLOW/ERANGE. Exact
 * and named targets regenerate at each wider stage. A local derivative lower bound converts the
 * forward interval and residual into a root enclosure before nearest-even rounding. Roots must stay
 * within the forward family's resources and below2^20; guarded work is limited to65536 bits. The
 * final owner escapes private scratch, defaults and host mode stay unchanged, and immutable sources
 * with separate result owners permit reentrant calls. No complex continuation is provided here.
 */
numf_t *numf_expint_inverse(const numr_t *source, bool complement, size_t precision);

/**
 * @brief Invert real Li on its branch above one while retaining the original target through refinement.
 * @param source Borrowed valid finite real-only target, unchanged and never retained.
 * @param precision Valid significant result precision, unchanged.
 * @return Independent numf_free() owner, or NULL with EINVAL/ENOMEM/EOVERFLOW/ERANGE. A separately
 * certified positive Ei root feeds a guarded exponential, whose propagated enclosure determines the
 * sole final rounding. Very negative targets may round to one. Forward/work limits follow the real
 * Ei inverse; no complex continuation occurs. Scratch, defaults, host mode and reentrancy follow that
 * operation, and a returned owner must be released or transferred by its caller.
 */
numf_t *numf_logint_inverse(const numr_t *source, size_t precision);

/**
 * @brief Evaluate normalised real sinc with original-source integer-turn reduction.
 * @param source Borrowed valid real-only source, unchanged and never retained.
 * @param precision Valid significant result budget, unchanged.
 * @return Independent numf_free() owner, or NULL with EINVAL/ENOMEM/EOVERFLOW/ERANGE. Exact zero
 * and integer identities produce finite owners at the explicit budget. Original exact and named
 * sources regenerate; phase tops are limited to32768 and work to65536 bits. Enclosed circular and
 * quotient work determines rounding. The owner escapes scratch; defaults and host mode stay
 * unchanged, and independent immutable calls are reentrant.
 */
numf_t *numf_sinc(const numr_t *source, size_t precision);

/**
 * @brief Invert normalised sinc on its real decreasing unit interval.
 * @param source Borrowed valid finite real-only target in [0,1], unchanged and never retained.
 * @param precision Valid significant result precision, unchanged.
 * @return Independent numf_free() owner, or NULL with EINVAL/EDOM/ENOMEM/EOVERFLOW/ERANGE.
 * Exact and named originals regenerate through progressive Newton work. Near one, subtraction
 * precedes floating capture and a defect series retains tiny roots. Explicit forward radii and
 * the derivative lower bound decide final nearest-even rounding. Work is limited to65536 bits.
 * The result escapes scratch, defaults/host mode stay unchanged, and immutable sources with
 * separate result owners permit reentrant calls. Complex inverse continuation is separate work.
 */
numf_t *numf_sinc_inverse(const numr_t *source, size_t precision);

/**
 * @brief Evaluate the real imaginary-axis sinc quotient sinh(pi*y)/(pi*y).
 * @param source Borrowed valid real imaginary coordinate, unchanged and never retained.
 * @param precision Valid significant result budget, unchanged.
 * @return Independent numf_free() owner, or NULL with EINVAL/ENOMEM/EOVERFLOW/ERANGE. Zero returns
 * one; coordinate magnitudes below65536 retain original-source refinement and a propagated
 * exponential/quotient enclosure. Work is limited to65536 bits. The owner escapes scratch;
 * defaults and host mode remain unchanged and immutable calls with separate owners are reentrant.
 */
numf_t *numf_sinc_imaginary(const numr_t *source, size_t precision);

/**
 * @brief Evaluate bounded non-axis Cartesian sinc from independently captured original coordinates.
 * @param real Borrowed valid real component, unchanged and never retained.
 * @param imaginary Borrowed valid imaginary component, unchanged; may alias real.
 * @param precision Valid significant result budget for both output components.
 * @return Independent numc_free() owner, or NULL with EINVAL/ENOMEM/EOVERFLOW/ERANGE. The caller
 * handles zero and real/imaginary axes separately. Magnitude-dependent circular, hyperbolic and
 * quotient error budgets determine separate final endpoint roundings; unresolved component cancellation
 * can exhaust guarded refinement. Exact and named coordinates regenerate on wider retries.
 * The owner captures all scratch data, defaults and
 * host mode remain unchanged, and immutable calls with independent owners are reentrant.
 */
numc_t *numc_sinc(const numr_t *real, const numr_t *imaginary, size_t precision);

/**
 * @brief Select unrounded native real Ei work for an enclosing family or an independent radius check.
 * @param source Borrowed non-zero finite input captured at working+32 bits, unchanged and never retained.
 * @param working Guarded significant budget from32 through65504, unchanged.
 * @param[out] result Required fresh destination assigned an independent numf_free() work owner on success.
 * @param[out] error Required absolute binary-radius exponent destination, assigned only on success.
 * @return One for enclosed work, zero outside algorithm resource selection, minus one with
 * EINVAL/ENOMEM/EOVERFLOW/ERANGE. No final public rounding occurs. Native unit, asymptotic and series
 * work share this declaration-only boundary; scratch stays local and defaults/host mode are unchanged.
 * The caller must capture or escape workspace work before its enclosing region expires.
 */
int numf_expint_work(const numf_t *source, size_t working, numf_t **result, __int128 *error);

/**
 * @brief Evaluate Cartesian Ei from independently recaptured original real-only components.
 * @param real Borrowed valid real-only component, unchanged and never retained.
 * @param imaginary Borrowed valid real-only component with the same lifetime policy; may equal real.
 * @param precision Valid final significant precision for both floating output components.
 * @return Independent numc_free() owner, or NULL with EINVAL/ENOMEM/EOVERFLOW/ERANGE. Non-real inputs
 * select the principal logarithmic continuation; exact real axes use the real principal value with
 * derivative-signed imaginary zero. Separate component intervals decide nearest-even rounding within
 * the family's documented experimental resources. No source/default/host-mode mutation or scratch
 * escape occurs. The final owner contains two ordinary Numr components and immutable calls are reentrant.
 */
numc_t *numc_expint(const numr_t *real, const numr_t *imaginary, size_t precision);

/**
 * @brief Evaluate Cartesian E1 from independently recaptured original real-only components.
 * @param real Borrowed valid real-only coordinate, unchanged and never retained.
 * @param imaginary Borrowed valid real-only coordinate, allowed to alias real, unchanged.
 * @param precision Valid significant precision for both output components.
 * @return Independent numc_free() owner, or NULL with EINVAL/ENOMEM/EOVERFLOW/ERANGE. Principal
 * non-real continuation shares the entire Ei recurrence at the opposite argument and the original
 * principal logarithm. Exact real axes keep real principal values and derivative-signed imaginary
 * zeros. Absolute component intervals control final rounding and the documented finite resources
 * may reject inputs. No source/default/host-mode changes occur; immutable calls are reentrant.
 */
numc_t *numc_expint_e1(const numr_t *real, const numr_t *imaginary, size_t precision);

/**
 * @brief Compute bounded principal Cartesian Ei work without publishing intermediate numerical owners.
 * @param real Borrowed finite real coordinate captured at working+32 bits, unchanged and never retained.
 * @param imaginary Borrowed non-zero finite imaginary coordinate with the same capture/lifetime policy.
 * @param working Guarded significant work budget from32 through65504, unchanged.
 * @param[out] result Required fresh pair assigned independent numf_free() work owners only on success.
 * @param[out] errors Required pair assigned absolute coordinate-radius exponents only on success.
 * @return One on success, zero outside argument/iteration selection or on a real axis, minus one with
 * EINVAL/ENOMEM/EOVERFLOW/ERANGE. The enclosing family owns final rounding and workspace escape.
 * No source/default/host-mode changes or retained addresses occur; immutable calls are reentrant.
 */
int numc_expint_work_parts(const numf_t *real, const numf_t *imaginary, size_t working,
                            numf_t **result, __int128 *errors);

/**
 * @brief Compute unrounded principal non-real E1 work with independent absolute component radii.
 * @param real Borrowed finite real coordinate captured at working+32 bits, unchanged.
 * @param imaginary Borrowed non-zero finite imaginary coordinate with the same capture policy.
 * @param working Guarded significant budget from32 through65504 bits, unchanged.
 * @param[out] result Required fresh pair assigned independent numf_free() owners together on success.
 * @param[out] errors Required pair assigned corresponding absolute binary-radius exponents on success.
 * @return One on success, zero outside algorithm resource selection or on a real axis, minus one
 * with EINVAL/ENOMEM/EOVERFLOW/ERANGE. The enclosing family owns final rounding and workspace
 * escape; no source/default/host-mode mutation or retained source occurs. Immutable calls are reentrant.
 */
int numc_expint_e1_work_parts(const numf_t *real, const numf_t *imaginary, size_t working,
                            numf_t **result, __int128 *errors);

/**
 * @brief Evaluate a bounded non-real inverse-integral germ from its original real-axis branch centre.
 * @param source Borrowed finite non-real Cartesian target, unchanged and never retained.
 * @param family Zero selects inverse Ei, one inverse E1 and two inverse Li; other values are invalid.
 * @param precision Valid significant output budget for both independent real-only components.
 * @return Independent numc_free() owner, or NULL with EINVAL/EDOM/ENOMEM/EOVERFLOW/ERANGE.
 * The positive real germ must be below256 and E1 requires a positive target real part. A conservative
 * derivative-scaled target disk selects a local straight continuation; targets outside it report EDOM.
 * Explicit forward/residual and contraction radii precede final rounding. Inverse Li propagates the
 * same root ball through the principal exponential. Work is limited to65536 bits and may exhaust
 * finite resources. Real axes belong to the facade. Source/default/host mode remain unchanged,
 * ordinary result ownership applies, and immutable calls with independent owners are reentrant.
 */
numc_t *numc_expint_inverse(const numc_t *source, unsigned family, size_t precision);

/** @brief Publish and consume a finite owner under ordinary numerical scope rules.
 * @param value Unique finite owner or NULL, consumed even on registration failure.
 * @return Owning public value released with num_destroy(), or invalid with allocation failure.
 * No source is retained; independent calls follow their calling thread's scope.
 */
number_t num_float_publish(numf_t *value);

/**
 * @brief Copy an already-inline floating payload into an independent public value.
 * @param value Borrowed validated floating payload, unchanged and never retained.
 * @return Allocation-free owning value when the payload is inline, invalid when it uses another
 * representation. Inline values own no separate allocation and need no scope registration; release
 * their handles normally with num_destroy(). Precision and signed zero survive. No errno, default
 * or host-mode change occurs. Immutable sources permit concurrent copies.
 */
number_t num_float_inline_copy(const numf_t *value);

/**
 * @brief Clone a validated floating handle through its owning representation.
 * @param number Borrowed live floating handle, unchanged and never retained.
 * @return Independent num_destroy() handle, or invalid on allocation/generation failure. Inline values
 * copy without allocation; named identities keep their original regeneration policy. Stored precision,
 * signed zero, scope registration, defaults and hardware mode are preserved. Calls are reentrant.
 */
number_t num_float_clone(number_t number);

/**
 * @brief Apply complete floating clone policy after native ordinary-owner admission declines.
 * @param number Borrowed live floating handle, unchanged and never retained.
 * @return Independent num_destroy() owner, or invalid on allocation or named-generation failure.
 * Inline, named, classified and scoped inputs retain their original clone semantics and precision.
 * Used by the native backend only. No default or host-mode change occurs; immutable calls are reentrant.
 */
number_t num_float_clone_fallback(number_t number);

/**
 * @brief Form the nearest-even reciprocal of a validated floating handle without collective wrappers.
 * @param number Required pointer to a borrowed live floating handle, unchanged and never retained.
 * @return Independent num_destroy() handle, or invalid with allocation/range failure. Signed zero,
 * infinity, NaN and named identities retain scalar reciprocal semantics. Host mode and defaults are
 * unchanged. Ordinary values retain their own precision; immortal descriptors use the current
 * default. Results escape temporary work before publication; immutable calls are reentrant.
 */
number_t num_float_inverse(const number_t *number);

/**
 * @brief Attempt floating multiply-then-accumulate with the existing two rounding boundaries.
 * @param accumulator Borrowed valid floating handle, unchanged and never retained.
 * @param left Borrowed valid floating multiplier, unchanged; may alias another input.
 * @param right Borrowed valid floating multiplier, unchanged.
 * @param subtract Subtract the rounded product when true; otherwise add it.
 * @param[out] result Required fresh destination, assigned only on acceptance or an accepted-path failure.
 * @return One when handled, zero for named/non-finite inputs with result unchanged, or minus one for
 * allocation/range failure with an invalid result. The product uses the multipliers' precision, then
 * accumulation uses the wider product/accumulator budget. No fused single-rounding substitution occurs.
 * Result ownership follows num_destroy() and the calling scope; defaults, inputs and host mode are
 * preserved. Independent calls are reentrant.
 */
int num_float_accumulate(const number_t *accumulator, const number_t *left, const number_t *right,
                           bool subtract, number_t *result);

/**
 * @brief Attempt homogeneous Cartesian multiply-then-accumulate with two rounding boundaries.
 * @param accumulator Borrowed valid complex handle, unchanged and never retained.
 * @param left Borrowed valid complex multiplier, unchanged; may equal another input.
 * @param right Borrowed valid complex multiplier, unchanged.
 * @param subtract Subtract the rounded product when true; otherwise add it.
 * @param[out] result Required fresh slot, assigned only when handled or on an accepted-path failure.
 * @return One on success, zero for exact/named/non-finite coordinates with result unchanged, or minus one
 * with an invalid result on allocation/range failure. Product and sum retain their separate precision
 * and rounding rules. Ownership follows num_destroy() and the active scope; temporary storage never
 * escapes, and inputs, defaults and host mode are preserved. Immutable independent calls are reentrant.
 */
int num_complex_accumulate(const number_t *accumulator, const number_t *left, const number_t *right,
                              bool subtract, number_t *result);

/**
 * @brief Copy a floating value with an explicitly selected sign without exposing its representation.
 * @param number Borrowed valid floating handle, unchanged and never retained or consumed.
 * @param mode Reverse the source sign, or select its positive/negative magnitude through concrete dispatch.
 * @return Independent num_destroy() handle, or invalid with the underlying allocation or capture error.
 * Inline values copy their complete bits without allocation. Other values retain the existing
 * floating-copy and named-source policy. Physical precision and ordinary scope rules survive;
 * defaults and host mode stay unchanged. Immutable source values permit reentrant calls.
 */
number_t num_float_with_sign(number_t number, number_sign_mode_t mode);

/**
 * @brief Apply full floating sign-copy policy after native ordinary-owner admission declines.
 * @param number Borrowed live floating handle, unchanged and never retained.
 * @param mode Reverse the source sign, or select its positive or negative magnitude.
 * @return Independent num_destroy() owner, or invalid on allocation or named-generation failure.
 * Inline, special, named and scoped inputs retain their original signed-zero and precision policy.
 * Used only by native dispatch; defaults and host mode remain unchanged and immutable calls are reentrant.
 */
number_t num_float_with_sign_fallback(number_t number, number_sign_mode_t mode);

/**
 * @brief Evaluate a validated floating Gaussian source directly into its independent public result.
 * @param number Borrowed validated floating handle, unchanged and never retained or consumed.
 * @param operation Valid Gaussian family index from zero through three, or four for the cumulative function.
 * @return Independent num_destroy() handle, or invalid with the underlying numerical, domain or
 * allocation error. Native results occupy the caller's return destination directly; other sources
 * use the same original-source refinement and mathematical limits as non-floating dispatch.
 * Precision, identities, zero signs and ordinary scope rules survive. Defaults and host mode stay
 * unchanged; immutable inputs permit reentrant calls.
 */
number_t num_float_normal(number_t number, unsigned operation);

/**
 * @brief Refine an original Gaussian source after its concrete short operation declines.
 * @param source Borrowed valid original handle, unchanged and never retained or consumed.
 * @param operation Valid Gaussian family index from zero through three, or four for the cumulative function.
 * @return Independent num_destroy() handle, or invalid with a numerical, domain or allocation error.
 * Named identities and mathematical limits precede finite refinement; exact and Cartesian sources
 * preserve their existing precision policies. No default or host-mode changes occur. Results follow
 * the calling thread's ordinary numerical scope and immutable inputs permit reentrant calls.
 */
number_t num_normal_fallback(number_t source, unsigned operation);

/** @brief Release a validated owning floating handle through its storage module.
 * @param[in,out] value Required live floating handle, cleared before payload release; its payload is consumed.
 * @return No value. Shared named constants remain alive; scoped roots are forgotten before release.
 * This backend callback has no allocation or failure path. It follows the calling thread's temporary
 * scope and must not race another mutation or release of the same handle.
 */
void num_float_destroy(number_t *value);

/** @brief Apply an owning arithmetic column to two validated floating handles.
 * @param left Borrowed live floating handle, unchanged and never retained.
 * @param right Borrowed live floating handle, possibly equal to left, unchanged and never retained.
 * @param operation Valid finite arithmetic column.
 * @return Independent result at the greater operand precision, or invalid on domain/range/allocation failure.
 * Release with num_destroy(); named values regenerate as needed and publication honours the calling scope.
 * Callers must first establish that both handles use the floating backend.
 */
number_t num_float_binary(const number_t *left, const number_t *right, numf_operation_t operation);

/**
 * @brief Add two validated homogeneous floating handles for the concrete owning dispatch column.
 * @param left Borrowed live floating handle, unchanged and never retained.
 * @param right Borrowed live floating handle, allowed to equal left, unchanged and never retained.
 * @return Independent result at the greater operand precision, released with num_destroy(), or invalid
 * on range/allocation failure. Named values regenerate as required and publication honours the calling
 * thread's scope. Callers establish the floating representation before using this declaration-only interface.
 */
number_t num_float_add(const number_t *left, const number_t *right);

/**
 * @brief Subtract two validated homogeneous floating handles for the concrete owning dispatch column.
 * @param left Borrowed live minuend floating handle, unchanged and never retained.
 * @param right Borrowed live subtrahend floating handle, allowed to equal left, unchanged and never retained.
 * @return Independent result at the greater operand precision, released with num_destroy(), or invalid
 * on range/allocation failure. Named generation and the calling thread's publication scope are preserved;
 * callers establish the floating representation before entering this controlled interface.
 */
number_t num_float_subtract(const number_t *left, const number_t *right);

/**
 * @brief Multiply two validated homogeneous floating handles for the concrete owning dispatch column.
 * @param left Borrowed live floating handle, unchanged and never retained.
 * @param right Borrowed live floating handle, allowed to equal left for a square, unchanged and never retained.
 * @return Independent result at the greater operand precision, released with num_destroy(), or invalid
 * on range/allocation failure. Named generation and the calling thread's publication scope are preserved;
 * callers establish the floating representation before entering this controlled interface.
 */
number_t num_float_multiply(const number_t *left, const number_t *right);

/**
 * @brief Square a validated floating handle without inspecting its source twice.
 * @param number Required borrowed live floating handle, unchanged and never retained.
 * @return Independent result released with num_destroy(), or invalid on allocation/range failure.
 * The result follows the source precision and ordinary multiplication's signed-zero, named-constant
 * and non-finite policies. Temporary scopes retain their existing result ownership. This concrete
 * entry requires the floating row to have been established by the caller; independent sources are reentrant.
 */
number_t num_float_square(const number_t *number);

/**
 * @brief Divide two validated homogeneous floating handles through their concrete owning column.
 * @param left Borrowed live dividend floating handle, unchanged and never retained.
 * @param right Borrowed live divisor floating handle, allowed to equal left, unchanged and never retained.
 * @return Independent result at the greater operand precision, released with num_destroy(), or invalid
 * on zero divisor, range or allocation failure. Named generation and the calling thread's publication
 * scope are preserved; callers establish the floating representation before entering this interface.
 */
number_t num_float_divide(const number_t *left, const number_t *right);

/**
 * @brief Apply the complete portable exact/mixed division policy from the native owning dispatcher.
 * @param left Borrowed live dividend, unchanged and never retained; invalid handles are rejected.
 * @param right Borrowed live non-zero divisor, allowed to equal left, unchanged and never retained.
 * @return Independently owned quotient released with num_destroy(), or invalid with EINVAL for invalid
 * handles, EDOM for division by zero, or range/allocation failure. Exact inputs retain exact fractions;
 * floating and complex coercion preserve their normal precision and the calling thread's scope.
 * This native fallback is not defined by the portable build, whose public entry owns the same policy.
 */
number_t num_div_fallback(number_t left, number_t right);

/**
 * @brief Apply the complete portable decimal-scaling policy from the native owning entry.
 * @param value Borrowed live or invalid real/Cartesian value, unchanged and never retained.
 * @param exponent Signed decimal exponent, including INT_MIN for floating components.
 * @return Independent num_destroy() owner, or invalid with EINVAL/ENOMEM/EOVERFLOW/ERANGE.
 * Exact values retain complete digits; floating values preserve their normal budgets, classes and
 * signed zeros. Calling scopes retain their normal registration policy. This bridge exists only in
 * native builds; the portable public entry implements the same policy. Immutable calls are reentrant.
 */
number_t num_mul_pow10_fallback(number_t value, int exponent);

/**
 * @brief Scale a known valid Cartesian handle through its independent component owner.
 * @param value Borrowed live Cartesian handle, unchanged and never retained; concrete dispatch validates its kind.
 * @param exponent Signed decimal exponent, including INT_MIN for floating components.
 * @return Independent num_destroy() owner at the collective effective budget, preserving exact and
 * signed-zero components independently, or invalid with EINVAL/ENOMEM/EOVERFLOW/ERANGE. Native and
 * portable entries share the same Numc mathematics and complete C publication fallback. No source,
 * default or host-mode changes occur; immutable calls are reentrant and no scratch escapes.
 */
number_t num_complex_decimal_scale(number_t value, int exponent);

/** @brief Evaluate and publish the principal square root of a validated floating handle.
 * @param value Borrowed live floating handle, unchanged and never retained.
 * @return Independent result at the operand precision, released with num_destroy(), or invalid on
 * allocation/range failure. Negative non-zero values use principal complex promotion; signed zero and
 * growing named constants retain their ordinary rules. Publication honours the calling scope.
 */
number_t num_float_square_root(number_t value);

/**
 * @brief Evaluate and publish the principal cube root of a validated floating handle.
 * @param value Borrowed live floating handle, unchanged and never retained.
 * @return Independent num_destroy() owner at the source precision, or invalid on allocation, range or
 * named-value materialisation failure. Negative non-zero inputs retain principal complex promotion;
 * signed zero, non-finite values, named identities and temporary scopes keep their ordinary policy.
 * Defaults and host rounding modes are unchanged; immutable independent calls are reentrant.
 */
number_t num_float_cube_root(number_t value);

/**
 * @brief Floor a validated floating handle without converting its binary scale to an exact rational.
 * @param value Borrowed live floating handle, unchanged and never retained; the dispatcher validates its kind.
 * @return Independent scoped num_destroy() owner at the source precision, or invalid with
 * ENOMEM/EOVERFLOW/ERANGE for allocation or named-value materialisation failure. Signed zero and
 * non-finite classes survive. The new floating owner requests exact integer presentation. Reentrant;
 * defaults and the host rounding mode are unchanged.
 */
number_t num_float_floor(number_t value);

/**
 * @brief Ceil a validated floating handle directly from its canonical binary significand.
 * @param value Borrowed live floating handle, unchanged and never retained; the dispatcher validates its kind.
 * @return Independent scoped num_destroy() owner at the source precision, or invalid with
 * ENOMEM/EOVERFLOW/ERANGE. Negative fractions that ceil to zero retain negative zero; infinities and
 * NaNs keep their classes. The new owner requests exact presentation. Reentrant, preserving defaults and host mode.
 */
number_t num_float_ceil(number_t value);

/**
 * @brief Round a validated floating handle to an integer, with exact halves away from zero.
 * @param value Borrowed live floating handle, unchanged and never retained; the dispatcher validates its kind.
 * @return Independent scoped num_destroy() owner at the source precision, or invalid with
 * ENOMEM/EOVERFLOW/ERANGE. Guard bits settle the half directly; signed zero and non-finite classes
 * survive. The new owner requests exact presentation. Reentrant, preserving defaults and host mode.
 */
number_t num_float_round(number_t value);

/** @brief Publish and consume a complex owner under ordinary numerical scope rules.
 * @param value Unique complex owner or NULL, consumed even on registration failure.
 * @return Owning public value released with num_destroy(), or invalid on allocation failure.
 * Embedded components are never registered again; the calling thread's scope owns only the root.
 */
number_t num_complex_publish(numc_t *value);

/**
 * @brief Publish and consume a freshly rounded floating Cartesian owner with integer presentation.
 * @param value Unique owner containing two ordinary floating coordinates, or NULL; consumed even on failure.
 * @return Scoped num_destroy() root with exact presentation, or invalid with ENOMEM on registration failure.
 * Neither component is registered separately. No component or precision conversion occurs, and the
 * original default and host mode remain unchanged. Independently owned publications are reentrant.
 */
number_t num_complex_publish_integral(numc_t *value);

/** @brief Borrow a read-only real handle without allocating or adopting its public owner.
 * @param value Borrowed real public handle, unchanged and never retained.
 * @return Shallow real view, invalid for a non-real representation. Never destroy or mutate the returned
 * handle; it expires with value. Immutable concurrent calls are safe.
 */
numr_t num_real_borrow(number_t value);

/**
 * @brief Capture a real mathematical operand while retaining endpoint distances and periodic source digits.
 * @param value Borrowed valid real component, unchanged and never retained beyond its operand lifetime.
 * @param operation Valid elementary identity, selecting its conversion sensitivity without parsing.
 * @param imaginary True for an input's imaginary coordinate, false for its real coordinate or a real scalar.
 * @param precision Valid non-zero working precision; endpoint cancellation and periodic phase can increase capture bits.
 * @param[out] owned Required fresh destination, set to NULL for a borrowed finite operand or an independent
 * conversion released with numf_free(). A borrowed result expires with value; a conversion expires with owned.
 * @return Read-only operand, or NULL with EINVAL/ENOMEM/EOVERFLOW; inputs/defaults are unchanged.
 * Ordinary floats retain every stored source bit, named constants regenerate and exact fractions are converted
 * only after their endpoint offset or phase magnitude has been measured. Periodic dyadics retain
 * every original significand bit. This input policy is not a universal function-rounding
 * certificate. Separate owners and destinations permit concurrent immutable calls.
 */
const numf_t *num_math_operand(const numr_t *value, numf_math_t operation, bool imaginary,
                               size_t precision, numf_t **owned);

/** @brief Move one real owner into ordinary public ownership.
 * @param value Required owning real address, cleared when consumed.
 * @return Owning value released with num_destroy(), or invalid on invalid input/registration failure.
 * Floats retain their precision; exact values retain their concrete representation. Calls follow local scopes.
 */
number_t num_real_export(numr_t *value);

/** @brief Clone a scalar or complex into an independently owned complex value.
 * @param value Borrowed live numerical handle. Scalars acquire an exact zero imaginary component.
 * @return Owner released with numc_free(), or NULL on invalid input/allocation failure. No source is retained.
 */
numc_t *num_complex_copy(number_t value);

/** @brief Dispatch a numerical binary operation with at least one inexact/complex representation.
 * @param left Borrowed valid handle. @param right Borrowed valid handle, possibly the same value.
 * @param operation Valid real arithmetic column, extended to complex arithmetic.
 * @return Owning result released with num_destroy(), or invalid on domain/allocation/range failure.
 * Real inputs never round before their selected operation; complex components retain independent real kinds.
 */
number_t num_numeric_binary(const number_t *left, const number_t *right, numr_operation_t operation);

/**
 * @brief Invert a validated floating or Cartesian value at its own effective significant-bit budget.
 * @param source Required pointer to a borrowed live floating or complex handle, unchanged and never retained; exact
 * Cartesian components retain their exact arithmetic where possible.
 * @return Independent num_destroy() owner, or invalid with EINVAL/EDOM/ENOMEM/EOVERFLOW.
 * Concrete dispatch applies the existing classified division policy with an exact numerator one
 * and an explicit source budget, so a later default change cannot widen an ordinary unary result.
 * Named/wholly exact sources use their ordinary effective-budget rules. Presentation belongs to
 * the public reciprocal facade; new owners honour its calling scope. Defaults and host mode are
 * unchanged, and immutable calls with independent result owners are reentrant.
 */
number_t num_numeric_inverse(const number_t *source);

/** @brief Apply one mathematical function with real-to-complex promotion where meaningful.
 * @param value Borrowed live public value. @param operation Valid elementary identity.
 * @return Owning result at effective precision, released with num_destroy(), or invalid on domain,
 * allocation/range failure. Sources/defaults are unchanged; independent calls are reentrant.
 */
number_t num_numeric_unary(number_t value, numf_math_t operation);

/**
 * @brief Evaluate an elementary family on a handle already established as Cartesian.
 * @param value Borrowed live Cartesian handle, unchanged and never retained; the caller validates its kind.
 * @param operation Valid elementary family identity, selecting the principal branch and its domain policy.
 * @return Independent Cartesian result released with num_destroy(), or invalid on domain, allocation or
 * exponent failure. Uses the source's floating precision, or the thread's default for exact components;
 * named coordinates regenerate as required. Publication honours the calling thread's temporary scope.
 * No output display override is added here: the owning public dispatcher applies its family policy.
 * Independent immutable sources permit reentrant calls without changing defaults or host rounding mode.
 */
number_t num_complex_unary(number_t value, numf_math_t operation);

/**
 * @brief Evaluate one validated floating scalar using its private classification and stored precision.
 * @param value Borrowed live floating handle, unchanged and never retained; other representations are invalid.
 * @param operation Elementary identity already validated by the representation dispatcher.
 * @return Independent owner released with num_destroy(), or invalid with the underlying domain,
 * allocation or exponent error. Shared constants follow the current precision policy. Principal complex
 * continuations retain the original real source; defaults and host mode remain unchanged. Calls are reentrant.
 */
number_t num_float_unary(number_t value, numf_math_t operation);

/**
 * @brief Evaluate an exact real source or the general path for a named floating source.
 * @param value Borrowed live real handle, validated by its representation dispatcher and never retained.
 * @param operation Valid elementary identity; named circular identities have already been considered.
 * @param precision Supported result budget established from the original source's effective precision.
 * @return Independent owner released with num_destroy(), or invalid with the underlying domain,
 * allocation or exponent error. Exact roots remain exact where possible; complex-domain promotion
 * captures the original source. No defaults or host mode are changed; immutable calls are reentrant.
 */
number_t num_numeric_real_unary(number_t value, numf_math_t operation, size_t precision);

/**
 * @brief Evaluate elementary work at an explicit budget without changing exact source components or defaults.
 * @param value Borrowed live real or complex source, unchanged and never retained.
 * @param operation Valid elementary operation identity.
 * @param precision Valid requested significant bits of the working result.
 * @return Independent num_destroy() owner, or invalid with EINVAL/EDOM/ENOMEM/EOVERFLOW. Exact rational
 * endpoint distances retain the ordinary shared capture policy; named values regenerate. Real domain
 * promotion uses the same principal complex kernel as the public elementary family. This controlled
 * composition entry does not alter public scalar signatures or process/thread defaults; immutable calls are reentrant.
 */
number_t num_unary_math_work(number_t value, numf_math_t operation, size_t precision);

/**
 * @brief Identify the periodic coordinate used by an elementary operation.
 * @param operation Valid elementary operation identity, unchanged.
 * @return Bit zero selects the real coordinate and bit one the imaginary coordinate;
 * zero means neither is periodic. The caller retains all operands and must include
 * the selected coordinate's positive exponent in absolute phase range-reduction work.
 * Allocates nothing, changes no numerical policy or errno, and is reentrant.
 */
unsigned num_math_phase_coordinates(numf_math_t operation);

/** @brief Compare real numerical values, or equality of complex components.
 * @param left Borrowed value. @param right Borrowed value. @param order Required order destination.
 * @return True on a real ordering, false with EDOM for a genuinely complex value or on failure.
 * Inputs are unchanged; no component storage escapes.
 */
bool num_numeric_compare(number_t left, number_t right, int *order);

/** @brief Convert original real numerical storage to nearest-even binary64 independently of host rounding.
 * @param value Borrowed scalar or real-axis complex container, unchanged and never retained.
 * @return Rounded binary64, signed infinity/zero on overflow/underflow, or NaN with EINVAL/EDOM or a
 * generation failure. Finite ordinary values and real-axis projections borrow their original storage
 * without allocating or rounding intermediate owners. Named caches retain their usual growing policy;
 * exact components delegate to the integer/rational conversion routes. No source, precision default or
 * host mode changes and immutable calls are reentrant.
 */
double num_numeric_double(number_t value);

/** @brief Extract the exact dyadic numerator and denominator represented by a finite owner.
 * @param value Borrowed floating public value. @param numerator Fresh output address.
 * @param denominator Distinct fresh output address. @return True with two integer owners released using
 * num_destroy(), or false on domain/allocation/range failure, preserving outputs. No source is retained.
 */
bool num_float_ratio(number_t value, number_t *numerator, number_t *denominator);

/**
 * @brief Extract the exact stored integer ratio of a finite scalar real value for numerical work.
 * @param value Borrowed integer, fraction or finite floating value; unchanged and never retained.
 * Named floating sources expose their materialised dyadic digits, not an exact ratio for the named constant.
 * @param[in,out] numerator Required live or cleared owning destination, distinct from denominator.
 * @param[in,out] denominator Required live or cleared owning destination, distinct from numerator.
 * @return True with independently owned integer parts, released with num_destroy(), or false with
 * EINVAL/EDOM/ENOMEM/EOVERFLOW while preserving both outputs. Either destination may hold the input value.
 * Ordinary temporary-scope rules apply. No defaults change; independent immutable calls are reentrant.
 * Public callers needing the numerator and denominator of an exact value use num_get_fraction_parts().
 */
bool number_real_fraction_parts(number_t value, number_t *numerator, number_t *denominator);

/** @brief Parse a decimal floating literal at the current default precision.
 * @param text Borrowed NUL-terminated decimal/scientific text, unchanged and never retained.
 * @return Owning finite value released with num_destroy(), or invalid on syntax/range/allocation failure.
 * Exponents currently use the exact integer power interface and must fit int.
 */
number_t num_float_from_string(const char *text);

/** @brief Render a finite owner as round-trippable decimal text.
 * @param value Borrowed owner, unchanged. @return Allocated NUL-terminated text released with free(), or
 * NULL on allocation/range failure; independent calls are reentrant and no source storage escapes.
 */
char *num_float_text(const numf_t *value);

/**
 * @brief Round a fixed finite point to native human decimal text.
 * @param value Borrowed finite owner, unchanged and never retained; named identities use the stored snapshot.
 * @param precision Significant decimal digits in general notation or decimal places in scientific notation;
 * a negative value uses the stored bit budget's decimal capacity. General precision zero means one.
 * @param scientific Whether to emit an uppercase E exponent and retain requested trailing zeros.
 * @return Independent free() buffer, or NULL with EINVAL/ENOMEM/EOVERFLOW on failure. Decimal rounding is
 * exact nearest-even using native integer ratios. Exponent-sized workspace is currently required. No host
 * rounding mode or global precision changes; calls on independent immutable values are reentrant.
 */
char *num_float_format_text(const numf_t *value, int precision, bool scientific);

/**
 * @brief Round an exact real integer or fraction to native human decimal text.
 * @param value Borrowed exact real value, unchanged and never retained.
 * @param bits Valid surrounding floating precision budget used only when decimal precision is omitted.
 * @param precision Significant decimal digits in general notation or decimal places in scientific notation;
 * a negative value selects the decimal capacity of bits. General precision zero means one.
 * @param scientific Whether to emit uppercase scientific notation with requested trailing zeros.
 * @return Independent free() buffer, or NULL with EINVAL/ENOMEM/EOVERFLOW. Exact rational halfway decisions
 * round to even without an intermediate binary approximation. Exponent-sized workspace is required;
 * sources/defaults are unchanged and independent calls are reentrant.
 */
char *num_exact_format_text(number_t value, size_t bits, int precision, bool scientific);

/** @brief Render real-only components without exposing their storage.
 * @param value Borrowed complex owner, unchanged. @return Allocated text released with free(), or NULL on
 * allocation/range failure; component formatting preserves exact fractions and floating precision.
 */
char *num_complex_text(const numc_t *value);

/** @brief Evaluate a principal elementary function on an independently typed complex value.
 * @param value Borrowed owner. @param operation Valid elementary identity. @param precision Result bits.
 * @return Owner released with numc_free(), or NULL on domain/range/allocation failure; sources are unchanged.
 * Guarded successive agreement is experimental accuracy evidence, not a universal rounding certificate.
 */
numc_t *numc_elementary(const numc_t *value, numf_math_t operation, size_t precision);

/**
 * @brief Form a principal Cartesian limit from an already classified non-finite real-axis source.
 * @param real Borrowed original NaN/infinity floating source, unchanged and never retained.
 * @param source Semantic classification/sign matching real, established by its owning representation.
 * @param imaginary_negative Side of the imaginary zero; use false for a scalar principal continuation.
 * @param operation Valid elementary identity, already checked by the representation dispatcher.
 * @param precision Supported binary result budget, retained independently by both components.
 * @return Independent numc_free() owner, or NULL with allocation/exponent/refinement failure. Discrete
 * components are initialised in their parent; composed finite angles retain widened agreement. Callers
 * establish all preconditions. No source, default or host mode changes; immutable calls are reentrant.
 */
numc_t *numc_elementary_nonfinite(const numf_t *real, numf_literal_t source, bool imaginary_negative,
                                  numf_math_t operation, size_t precision);

/**
 * @brief Allocate a parent with one directly rounded catalogue constant and one validated discrete limit.
 * @param prefix Parent-owned leading bytes, checked before alignment and allocation.
 * @param literal Semantic zero/unit, infinity or NaN recipe for the non-constant component.
 * @param constant Valid finite non-zero catalogue identity.
 * @param constant_part Zero for a real constant, one for an imaginary constant; validated by the caller.
 * @param negative Whether to negate the catalogue value.
 * @param precision Supported final binary budget, established by the original operands.
 * @param[out] real_copy Required destination for the embedded real component.
 * @param[out] imaginary_copy Required distinct destination for the embedded imaginary component.
 * @return Allocated parent base with uninitialised prefix, or NULL with EINVAL/ENOMEM/EOVERFLOW and
 * unchanged outputs. The existing guarded immutable constant generation supplies the rounding source;
 * its nearest-even word plan writes directly into final embedded storage. Destroy component handles
 * before num_owned_release() of the parent. No source, default or host mode changes; immutable calls are reentrant.
 */
void *numf_allocate_constant_pair(size_t prefix, numf_literal_t literal, numf_constant_t constant,
                                   unsigned constant_part, bool negative, size_t precision,
                                   numf_t **real_copy, numf_t **imaginary_copy);

/**
 * @brief Construct one Cartesian catalogue-angle limit without a disposable rounded constant owner.
 * @param literal Validated semantic recipe for the non-constant component.
 * @param constant Valid finite non-zero catalogue identity.
 * @param constant_part Zero for a real constant, one for an imaginary constant; established by the caller.
 * @param negative Whether to negate the catalogue value.
 * @param precision Supported final binary budget established from the original live operands.
 * @return Independent numc_free() owner, or NULL with EINVAL/ENOMEM/EOVERFLOW. The catalogue value is
 * rounded directly into its parent's component using the existing constant-generation policy. No recipe
 * is retained, and no source, default or host-mode changes occur. Independent constructions are reentrant.
 */
numc_t *numc_constant_pair(numf_literal_t literal, numf_constant_t constant, unsigned constant_part,
                            bool negative, size_t precision);

/**
 * @brief Attempt a fused enclosed circular profile or inverse of a non-real complex source.
 * @param value Borrowed live complex owner, unchanged and never retained; named components decline.
 * Forward profiles require both component magnitudes between2^-17 and one; inverse profiles require
 * the two transformed affine magnitudes between1/64 and four, with separated non-zero output components.
 * @param profile Circular index zero through seven: versin, vercos, coversin, covercos, followed by
 * their halves. Indices eight through fifteen select the corresponding principal inverses.
 * @param precision Valid requested significant precision for both final components.
 * @param[out] result Required destination assigned an independent numc_free() owner only on acceptance.
 * @return One for common component endpoint roundings, zero for unsupported inputs or unresolved
 * cancellation, minus one with EINVAL/ENOMEM/EOVERFLOW on failure. A shared guarded finite pair
 * forms the complete profile/inverse before either component's sole rounding. No public intermediate owner,
 * numerical reference engine, retained workspace or default change is involved. Independent calls
 * on immutable sources are reentrant; source lifetimes need only cover this call.
 */
int numc_circular_profile_enclosed(const numc_t *value, unsigned profile, size_t precision, numc_t **result);

/**
 * @brief Evaluate one unrounded elementary work pair without public intermediate complex owners.
 * @param real Borrowed materialised finite real coordinate, unchanged and never retained.
 * @param imaginary Borrowed materialised finite imaginary coordinate, possibly equal to real, unchanged.
 * @param operation Supported elementary identity in the ordinary complex dispatch table.
 * @param working Valid guarded significant binary precision, selected by the enclosing mathematical family.
 * @param[out] real_result Fresh required destination for an independent numf_free() work owner.
 * @param[out] imaginary_result Fresh distinct required destination for an independent numf_free() work owner.
 * @return True after assigning both owners; false with EINVAL/EDOM/ENOMEM/EOVERFLOW leaves both destinations
 * unchanged. No input is consumed. This is internal work rather than final certified rounding: callers
 * must propagate a proved enclosure or retain their documented guarded-agreement policy. Workspace
 * owners must be captured or escaped before their enclosing workspace returns. Immutable calls are reentrant.
 */
bool numc_elementary_work_parts(const numf_t *real, const numf_t *imaginary, numf_math_t operation,
                                size_t working, numf_t **real_result, numf_t **imaginary_result);

/**
 * @brief Evaluate principal logarithm work and retain the existing separated-output absolute radius.
 * @param real Borrowed finite real input, with at most one relative working ulp of capture uncertainty.
 * @param imaginary Borrowed finite imaginary input under the same lifetime and uncertainty rules.
 * @param working Valid significant work budget; neither source is consumed, changed or retained.
 * @param[out] result Required fresh pair assigned numf_free() owners after successful work.
 * @param[out] error Required destination assigned the common absolute radius exponent only for return1.
 * @return One for separated output components, an exact positive-real-axis imaginary zero, or a positive
 * real coordinate at least16 with phase magnitude at least2^-65 and |Im|/Re below one half, using
 * the existing elementary logarithm's2^18*working relative-ulp proof plus two conservative bits.
 * Zero supplies valid work outside that proof domain, leaving error unchanged. Minus one reports
 * EINVAL/EDOM/ENOMEM/EOVERFLOW/ERANGE and preserves both destinations. The caller propagates the
 * radius, owns final rounding and captures or escapes scratch before expiry. Defaults and host mode
 * are unchanged; independent immutable sources and output destinations permit concurrent calls.
 */
int numc_logarithm_work_parts(const numf_t *real, const numf_t *imaginary, size_t working,
                               numf_t **result, __int128 *error);

/**
 * @brief Evaluate principal logarithm work with independent real-norm and imaginary-phase radii.
 * @param real Borrowed finite materialised real coordinate with at most one relative working ulp of uncertainty.
 * @param imaginary Borrowed finite materialised imaginary coordinate under the same lifetime and uncertainty rules.
 * @param working Valid significant binary work budget; neither source is consumed, changed or retained.
 * @param[out] result Required fresh pair assigned independent numf_free() owners after successful evaluation.
 * @param[out] error Required two-element destination assigned absolute radius exponents only for return one.
 * @return One when the logarithmic real magnitude is at least2^-9, using the established2^18*working
 * real-log radius and2^14*working atan2 radius, each with two conservative extra bits. A positive-real-axis
 * exact imaginary zero uses INT64_MIN for that component's zero radius. Zero supplies valid work outside
 * this proof domain and leaves error unchanged. Minus one reports EINVAL/EDOM/ENOMEM/EOVERFLOW/ERANGE,
 * preserving both destinations. The caller propagates the radii and owns final endpoint rounding;
 * workspace owners must be captured or escaped before expiry. Immutable independent calls are reentrant,
 * and no source, precision-default or host-mode changes occur.
 */
int numc_logarithm_component_work_parts(const numf_t *real, const numf_t *imaginary, size_t working,
                                         numf_t **result, __int128 error[2]);

/**
 * @brief Multiply two native Cartesian work pairs without constructing public numerical owners.
 * @param left Required pair of borrowed finite real and imaginary coordinates, unchanged and not retained.
 * @param right Required pair of borrowed coordinates; either coordinate may alias a left coordinate.
 * @param working Valid guarded significant binary precision selected by the enclosing family.
 * @param[out] result Required fresh two-element destination assigned independent numf_free() owners
 * only after both coordinates succeed. Equal operand pairs share the factored square kernel; wide
 * well-balanced non-identical operands use a three-product Cartesian identity with the caller's
 * component error budget. Other products fuse each exact pair before its sole coordinate rounding,
 * preserving tiny components without subtraction of large unrelated products.
 * @return True on success, false with EINVAL/ENOMEM/EOVERFLOW/ERANGE, leaving result unchanged.
 * The caller supplies the enclosing error policy and captures or escapes workspace owners before
 * return. No public intermediate, source mutation, default change or retained pointer occurs.
 */
bool numc_product_work_parts(const numf_t *const left[2], const numf_t *const right[2],
                              size_t working, numf_t **result);

/**
 * @brief Divide two native Cartesian pairs through the shared mathematical quotient kernel.
 * @param left Required borrowed finite numerator pair, unchanged and never retained.
 * @param right Required borrowed finite non-zero divisor pair, unchanged; may alias left.
 * @param working Valid guarded significant budget selected by the enclosing family.
 * @param[out] result Required fresh pair assigned independent numf_free() owners only on success.
 * @return True on success, false with EINVAL/EDOM/ENOMEM/EOVERFLOW/ERANGE, preserving result.
 * This is unrounded work requiring the enclosing family's error policy. Workspace owners must
 * be captured or escaped before return; defaults, host mode and sources remain unchanged.
 * Immutable inputs with independent destinations permit concurrent calls.
 */
bool numc_quotient_work_parts(const numf_t *const left[2], const numf_t *const right[2],
                               size_t working, numf_t **result);

/**
 * @brief Evaluate an unrounded entire error-function pair for an enclosing family or independent probe.
 * @param real Borrowed finite real coordinate with at most one relative working ulp of capture uncertainty.
 * @param imaginary Borrowed finite imaginary coordinate, with the same lifetime and uncertainty policy.
 * @param complement True for erfc, false for erf; both sources remain unchanged and are never retained.
 * @param working Valid guarded significant binary precision of at least32 bits.
 * @param[out] result Required fresh two-element destination assigned independent numf_free() owners
 * only after both components succeed. Workspace owners must be captured or escaped before return.
 * @param[out] error Required conservative absolute component-radius exponent2^error, assigned on success.
 * @return True on success, false with EINVAL/ENOMEM/EOVERFLOW/ERANGE, leaving destinations unchanged.
 * The enclosing caller retains range/work limits and final endpoint rounding; independent probes
 * verify the proposed bounds before publication. No public intermediate, reference digits, retained
 * scratch, source/default mutation or host-mode change occurs. Immutable calls are reentrant.
 */
bool numc_error_work_parts(const numf_t *real, const numf_t *imaginary, bool complement,
                            size_t working, numf_t **result, __int128 *error);

/**
 * @brief Evaluate an entire error function from two original real-only source coordinates.
 * @param real Borrowed valid original real coordinate, unchanged and never retained.
 * @param imaginary Borrowed valid original imaginary coordinate, unchanged, with the same lifetime.
 * @param complement True for erfc, false for erf.
 * @param precision Valid requested significant binary precision for both final components.
 * @return Independent numc_free() owner, or NULL with EINVAL/ENOMEM/EOVERFLOW/ERANGE. Original
 * exact and named sources are recaptured at every larger work budget; final component enclosures
 * must round identically at their endpoints. Non-real coordinates have magnitudes below 256;
 * work is limited to 65,536 bits and 100,000 terms.
 * Only the final persistent Numr-based pair escapes; defaults and host mode remain unchanged,
 * and independent immutable calls are reentrant. Numerical reference engines supply no digits.
 */
numc_t *numc_error(const numr_t *real, const numr_t *imaginary, bool complement, size_t precision);

/**
 * @brief Evaluate the principal inverse error family from two original real-only components.
 * @param real Borrowed valid original real coordinate, unchanged and never retained.
 * @param imaginary Borrowed valid original imaginary coordinate, unchanged; signed zero selects cut sides.
 * @param complement True for inverse erfc, false for inverse erf.
 * @param precision Requested final significant budget for both nearest-even coordinates.
 * @return Independent numc_free() owner, or NULL with EINVAL/EDOM/ENOMEM/EOVERFLOW/ERANGE.
 * Exact and named coordinates regenerate on wider retries. A central residual bound or a local
 * Rouche disc within the principal branch region precedes common endpoint rounding. Infinite
 * endpoints and exhausted finite work limits return ERANGE. Only the final persistent pair escapes;
 * defaults and host mode are unchanged and independent immutable calls are reentrant.
 */
numc_t *numc_error_inverse(const numr_t *real, const numr_t *imaginary, bool complement, size_t precision);

/**
 * @brief Inspect a principal inverse trial point and its independent absolute root-radius exponent.
 * @param real Borrowed valid original real coordinate, unchanged and never retained.
 * @param imaginary Borrowed valid original imaginary coordinate, unchanged and never retained.
 * @param complement True for inverse erfc, false for inverse erf.
 * @param precision Original source's effective significant budget, unchanged.
 * @param working Explicit guarded significant budget in[96,65500] for the returned trial point.
 * @param[out] error Required fresh destination assigned a strict radius exponent only on success.
 * @return Independent numc_free() work owner, or NULL with EINVAL/EDOM/ENOMEM/EOVERFLOW/ERANGE.
 * This controlled probe interface does not claim final precision rounding. No source or scratch
 * is retained, defaults and host mode are unchanged, and immutable independent calls are reentrant.
 */
numc_t *numc_error_inverse_work(const numr_t *real, const numr_t *imaginary, bool complement,
                                 size_t precision, size_t working, __int128 *error);

/**
 * @brief Evaluate a Gaussian density, log density or principal inverse from two original real components.
 * @param real Borrowed valid original real coordinate, unchanged and never retained.
 * @param imaginary Borrowed valid original imaginary coordinate, unchanged; signed zero selects branch sides.
 * @param operation Zero for density, one for analytic log density, two for density inverse, three for log inverse.
 * @param precision Valid requested significant binary precision for both final coordinates.
 * @return Independent numc_free() owner, or NULL with EINVAL/EDOM/ENOMEM/EOVERFLOW/ERANGE. No intermediate
 * public complex value is constructed. Exact and named coordinates are recaptured from their sources on
 * each wider pass. Quadratics and separated bounded inverse roots use error enclosures; other final
 * principal compositions retain experimental guarded-agreement accuracy.
 * Components preserve independent numr storage and no temporary workspace or source storage escapes.
 */
numc_t *numc_normal(const numr_t *real, const numr_t *imaginary, unsigned operation, size_t precision);

/**
 * @brief Evaluate both circular or hyperbolic functions using shared complex working pairs.
 * @param value Borrowed live complex owner, unchanged and never retained.
 * @param hyperbolic True for sinh/cosh, false for sin/cos.
 * @param precision Valid requested significant precision for all four output components.
 * @param[out] sine Required fresh destination for an independent numc_free() owner.
 * @param[out] cosine Required distinct fresh destination for an independent numc_free() owner.
 * @return True after publishing both results; false with EINVAL/ENOMEM/EOVERFLOW leaves both unchanged.
 * Reduced arguments use explicit component enclosures; other arguments retain experimental guarded
 * successive agreement. Scratch and source storage never escape; immutable calls are reentrant.
 */
bool numc_elementary_pair(const numc_t *value, bool hyperbolic, size_t precision, numc_t **sine, numc_t **cosine);

/**
 * @brief Evaluate the complex continuation of a borrowed real value without allocating an input wrapper.
 * @param value Borrowed valid real handle, unchanged and never retained.
 * @param operation Valid elementary identity.
 * @param precision Required non-zero result precision.
 * @return Independent complex owner released with numc_free(), or NULL with EINVAL/EDOM/ENOMEM/EOVERFLOW.
 * A synchronous stack-local view supplies an exact zero imaginary component. No source storage escapes
 * or is released; the returned components are independent. Immutable source calls are reentrant.
 */
numc_t *numc_elementary_real(const numr_t *value, numf_math_t operation, size_t precision);

/** @brief Evaluate a floating or principal non-integral power using guarded native arithmetic.
 * @param base Borrowed valid value. @param exponent Borrowed valid exponent.
 * @return Owner released with num_destroy(), or invalid on domain/range/allocation failure. Integer
 * exponents use repeated squaring; other exponents use the principal logarithm. Inputs remain unchanged.
 */
number_t num_numeric_power(number_t base, number_t exponent);
