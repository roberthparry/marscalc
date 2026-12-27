/**
 * @file number_math.h
 * @brief Controlled elementary-function identities and finite numerical evaluation.
 *
 * The numerical facade, real/complex families and differential tests share operation identities without
 * seeing finite storage or callback tables. A controlled developer interface reproduces immutable
 * Gamma coefficient grids. Implementations remain independent of reference libraries.
 * These experimental kernels use guarded refinement; universal correct-rounding certification is pending.
 *
 * This interface is private to Number and its own verification clients. Other modules use
 * number-t.h or the controlled Number facades in src/internal/.
 *
 */
#pragma once
#if !defined(MARS_NUMBER_MATH_INTERNAL_ACCESS) && \
    (!defined(__INTELLISENSE__) || !defined(__INCLUDE_LEVEL__) || __INCLUDE_LEVEL__ > 0)
#error "Define MARS_NUMBER_MATH_INTERNAL_ACCESS immediately before this header"
#endif

#define MARS_NUMBER_FLOAT_INTERNAL_ACCESS
#include "number_float.h"

/**
 * @brief Select the working precision of a binary numerical operation.
 * @param a Borrowed live first argument, unchanged and never retained.
 * @param b Borrowed live second argument, unchanged and never retained.
 * @return Greater stored working precision, or the current default when neither argument has one.
 * Exact scalar inputs do not enlarge an existing floating budget. No allocation or default change occurs.
 */
size_t number_pair_precision(number_t a, number_t b);

/**
 * @brief Select one mathematical working precision from an argument list.
 * @param values Borrowed readable arguments, unchanged; NULL is permitted only for zero count.
 * @param count Number of live arguments to inspect; no argument or array address is retained.
 * @return Greatest stored working precision, or the current default when all arguments are exact.
 * NULL with non-zero count returns zero with EINVAL. The required argument traversal allocates nothing
 * and leaves defaults unchanged; independent immutable calls are reentrant.
 */
size_t number_working_precision(const number_t *values, size_t count);

/**
 * @brief Rebuild both bounded log-Gamma coefficient grids using native wider arithmetic.
 * @param[out] narrow Required 64-by-two destination for signed two's-complement126-grid words,
 * least-significant word first. Storage belongs to the caller and is never retained.
 * @param[out] wide Required 72-by-three destination for signed two's-complement160-grid words,
 * with the same ownership and word order; it must not overlap narrow or counts.
 * @param[out] counts Required two-element destination for the retained narrow and wide term counts.
 * @return True after complete construction and native coefficient-norm checks. False leaves all
 * destinations unchanged with EINVAL/ENOMEM/EOVERFLOW/ERANGE. This developer-generation interface
 * does not use the immutable seed, change defaults or host mode, or retain temporary numerical
 * owners. Independent output arrays permit reentrant calls. Ordinary callers use number-t.h.
 */
bool numf_gamma_fixed_generate(uint64_t narrow[64][2], uint64_t wide[72][3], unsigned counts[2]);

/**
 * @brief Form a finite non-negative integer power using shared logarithmic-cost binary powering.
 * @param source Borrowed finite base, unchanged and never retained; either sign is permitted.
 * @param exponent Non-negative integer exponent, including zero, which yields one.
 * @param precision Valid working significant bits; every multiplication rounds at this precision.
 * @return Independent numf_free() owner, or NULL with EINVAL/ENOMEM/EOVERFLOW on failure. A caller
 * using the temporary workspace must escape retained results and include accumulated multiplication
 * errors in its own enclosure. Defaults are unchanged and independent immutable calls are reentrant.
 */
numf_t *numf_integer_power_work(const numf_t *source, uint64_t exponent, size_t precision);

/**
 * @brief Attempt a bounded finite integer power with certified final nearest-even rounding.
 * @param source Borrowed live floating base, unchanged and never retained; either sign is permitted.
 * @param exponent Non-negative integer exponent. The bounded path admits orders two through sixty-four.
 * @param precision Valid requested significant bits; the answer refers to the original stored dyadic value.
 * @param[out] result Required destination changed only on acceptance; release its owner with numf_free().
 * @return One on success, zero with output and errno unchanged for named/special sources, unsupported
 * exponents or an ambiguous enclosure whose exact fallback exceeds 65536 bits, or minus one with
 * ENOMEM/EOVERFLOW on failure. Signed zeros and nearest-even ties are preserved. Exact powers share
 * the normal integer multiplication selection; scratch never escapes. Defaults and host mode stay unchanged; reentrant.
 */
int numf_integer_power_bounded(const numf_t *source, unsigned long exponent, size_t precision, numf_t **result);

/**
 * @brief Enclose a positive real power using the original finite base and exponent.
 * @param base Borrowed ordinary positive finite source, unchanged and never retained.
 * @param exponent Borrowed ordinary finite real exponent, unchanged; may equal base.
 * @param precision Valid requested significant result bits.
 * @param[out] result Required fresh destination, changed only on successful certification.
 * @return One for an independent numf_free() result, zero outside bounded logarithm/exponent
 * magnitudes or when endpoint rounding remains ambiguous, or minus one with EINVAL/ENOMEM/EOVERFLOW.
 * Special values, named identities and unsupported bounds decline to the caller's general path.
 * Small positive half-integers retain an exact odd power before one correctly rounded square root.
 * Acceptance requires common rounding of an explicitly propagated error interval. No source,
 * precision default or host mode changes; independent immutable calls are reentrant.
 */
int numf_power_bounded(const numf_t *base, const numf_t *exponent, size_t precision, numf_t **result);

/**
 * @brief Capture the positive factorial scale shared by real and Cartesian Gamma derivatives.
 * @param order Positive derivative order; the returned scale is (order-1)!.
 * @param precision Supported significant-bit budget for the independently rounded result.
 * @return Independent numf_free() owner, or NULL with EINVAL/ENOMEM/EOVERFLOW/ERANGE. Small orders
 * use the exact integer factorial; larger orders use the existing enclosed Gamma kernel without
 * materialising every integer digit. Workspace consumers escape retained owners as usual. Sources,
 * defaults and the host rounding mode remain unchanged; independent calls are reentrant.
 */
numf_t *numf_polygamma_factorial_scale(unsigned order, size_t precision);

/**
 * @brief Advance a normalised differentiated Stirling coefficient factor by one even index.
 * @param[in,out] ratio Required current owning factor (order)_(2*index)/(2*index-2)!, replaced only on success.
 * @param order Positive derivative order, unchanged.
 * @param index Positive current coefficient index; order+2*index+1 must fit long.
 * @param precision Supported significant working precision for four scalar operations.
 * @return True after replacing and releasing the previous factor, or false with EINVAL/ENOMEM/
 * EOVERFLOW, preserving its owner and value. The next factor multiplies by (order+2*index) and
 * (order+2*index+1), then divides by (2*index) and (2*index-1). Rounding-error propagation and final
 * acceptance belong to the caller. No default/host-mode changes occur; distinct owners permit reentrant calls.
 */
bool numf_polygamma_ratio_advance(numf_t **ratio, unsigned order, size_t index, size_t precision);

/**
 * @brief Combine unrounded log-Gamma values for a shared real log-absolute-Beta composition.
 * @param sources Three borrowed finite non-pole captures in a, b, a+b order, unchanged and never retained.
 * Each capture has at most one relative working ulp of uncertainty; the sum is captured independently.
 * @param precision Valid guarded working significant bits of at least32, unchanged along with defaults.
 * @param[out] negative_beta Required destination for the quotient's sign, assigned on success.
 * @param[out] error Required exponent of a combined absolute error radius, assigned on success.
 * @return Independent unrounded owner released with numf_free(), or NULL with EINVAL/EDOM/ENOMEM/
 * EOVERFLOW/ERANGE. Final rounding belongs to the composing family, including when logarithmic terms
 * cancel to zero. No temporary or mutable coefficient storage escapes; immutable calls are reentrant.
 */
numf_t *numf_logbeta_value_work(const numf_t *const sources[3], size_t precision,
                                bool *negative_beta, __int128 *error);

/** @brief Direct incomplete-Gamma output columns shared by the real, complex and public coordinators. */
typedef enum _numf_gamma_inc_kind_t {
    NUMF_GAMMA_INC_LOWER, /**< Lower incomplete Gamma, gamma(a,z). */
    NUMF_GAMMA_INC_UPPER, /**< Upper incomplete Gamma, Gamma(a,z). */
    NUMF_GAMMA_INC_P, /**< Regularised lower tail, gamma(a,z)/Gamma(a). */
    NUMF_GAMMA_INC_Q, /**< Regularised upper tail, Gamma(a,z)/Gamma(a). */
    NUMF_GAMMA_INC_COUNT /**< Exclusive direct-index bound. */
} numf_gamma_inc_kind_t;


/** @brief Elementary operation indices, shared by native real and complex family dispatch. */
typedef enum _numf_math_t {
    NUMF_EXP, /**< Exponential. */
    NUMF_EXPM1, /**< Exponential minus one without near-zero cancellation. */
    NUMF_EXP2, /**< Base-two exponential. */
    NUMF_EXP10, /**< Base-ten exponential. */
    NUMF_LOG, /**< Natural logarithm. */
    NUMF_LOG1P, /**< Logarithm of one plus the argument. */
    NUMF_LOG2, /**< Base-two logarithm. */
    NUMF_LOG10, /**< Base-ten logarithm. */
    NUMF_SIN, /**< Circular sine. */
    NUMF_COS, /**< Circular cosine. */
    NUMF_TAN, /**< Circular tangent. */
    NUMF_ASIN, /**< Principal inverse sine. */
    NUMF_ACOS, /**< Principal inverse cosine. */
    NUMF_ATAN, /**< Principal inverse tangent. */
    NUMF_SEC, /**< Reciprocal cosine. */
    NUMF_COSEC, /**< Reciprocal sine. */
    NUMF_COT, /**< Reciprocal tangent. */
    NUMF_SINH, /**< Hyperbolic sine. */
    NUMF_COSH, /**< Hyperbolic cosine. */
    NUMF_TANH, /**< Hyperbolic tangent. */
    NUMF_ASINH, /**< Inverse hyperbolic sine. */
    NUMF_ACOSH, /**< Principal inverse hyperbolic cosine. */
    NUMF_ATANH, /**< Principal inverse hyperbolic tangent. */
    NUMF_SECH, /**< Reciprocal hyperbolic cosine. */
    NUMF_COSECH, /**< Reciprocal hyperbolic sine. */
    NUMF_COTH, /**< Reciprocal hyperbolic tangent. */
    NUMF_MATH_SQRT, /**< Principal square root. */
    NUMF_CUBRT, /**< Real cube root. */
    NUMF_ASEC, /**< Principal inverse secant. */
    NUMF_ACOSEC, /**< Principal inverse cosecant. */
    NUMF_ACOT, /**< Principal inverse cotangent. */
    NUMF_ASECH, /**< Principal inverse hyperbolic secant. */
    NUMF_ACOSECH, /**< Principal inverse hyperbolic cosecant. */
    NUMF_ACOTH, /**< Principal inverse hyperbolic cotangent. */
    NUMF_MATH_COUNT /**< Exclusive function bound. */
} numf_math_t;

/**
 * @brief Attempt an enclosed real versine, coversine or corresponding half-angle profile.
 * @param source Borrowed finite argument in radians, unchanged and never retained. A rounded original
 * rational or named source contributes at most one relative working ulp of capture uncertainty.
 * @param profile Direct family index: versin, vercos, coversin, covercos, then their halves, zero through seven.
 * @param working Valid guarded significant bits, at least32 and strictly greater than precision.
 * @param precision Valid requested nearest-even significant bits.
 * @param[out] result Fresh required destination, assigned an independent numf_free() owner only on acceptance.
 * @return One for a proved common endpoint rounding, zero for insufficient range-reduction/cancellation
 * guards or an unresolved midpoint, and minus one with EINVAL/ENOMEM/EOVERFLOW on failure. Source
 * capture and circular work errors propagate before final rounding. Tiny versines use a squared
 * half-angle sine instead of subtracting a cosine from one. Retry from the original source with
 * wider working precision. No scratch escapes; defaults stay unchanged and immutable calls are reentrant.
 */
int numf_circular_profile_enclosed(const numf_t *source, unsigned profile, size_t working,
                                    size_t precision, numf_t **result);

/**
 * @brief Attempt a bounded native circular profile for a short original dyadic.
 * @param source Borrowed finite source, unchanged; only at most 53 stored bits and 2^-17 <= abs(source) < 1/2 apply.
 * @param profile Forward circular profile index from zero through seven; other indices decline.
 * @param precision Valid non-zero final precision, at most 53 bits for this path.
 * @param[out] result Required destination, changed only after the integer endpoint decision accepts;
 * release its independent persistent owner with numf_free().
 * @return One for accepted endpoints, zero for a declined domain/platform or ambiguous rounding,
 * minus one with EINVAL/ENOMEM/EOVERFLOW after failure. A 64-bit native significand and the existing
 * factorial coefficients establish the error bound without changing the host rounding mode. No
 * source, default or scope changes occur; immutable sources support independent concurrent calls.
 */
int numf_circular_profile_native(const numf_t *source, unsigned profile, size_t precision, numf_t **result);

/**
 * @brief Attempt an independently enclosed short native principal inverse circular profile.
 * @param source Borrowed original non-negative dyadic with at most106 stored bits; only [1/8,1/2) applies.
 * @param profile Circular profile index zero through seven; other indices decline.
 * @param precision Valid non-zero requested nearest-even significant precision, at most106 bits here.
 * @param[out] result Required destination assigned an independent numf_free() owner only on acceptance.
 * @return One for identical integer endpoint roundings, zero for unsupported range/platform or an
 * unresolved midpoint, minus one with EINVAL/ENOMEM/EOVERFLOW after failure. A native seed is verified
 * through a separately bounded factorial polynomial and principal-interval derivative; its accuracy
 * is never assumed. The two-word path retains original affine digits and an enclosed Newton correction.
 * Inputs, defaults and host rounding mode stay unchanged. No source is retained;
 * immutable calls are independently reentrant and no workspace owner escapes.
 */
int numf_inverse_circular_profile_native(const numf_t *source, unsigned profile, size_t precision, numf_t **result);

/**
 * @brief Round a principal inverse circular profile on a non-negative finite argument below one.
 * @param source Borrowed original dyadic, unchanged; negative or out-of-range values decline.
 * @param profile Circular profile index from zero through seven.
 * @param working Valid guarded working budget, greater than precision and at least 32 bits.
 * @param precision Valid final significant binary result precision.
 * @param[out] result Required destination, changed only on acceptance; release with numf_free().
 * @return One for accepted enclosure endpoints, zero for a declined domain or ambiguous rounding,
 * minus one with EINVAL/ENOMEM/EOVERFLOW on failure. Factoring the original affine endpoints
 * retains tiny arguments and distances from one without pre-rounded inverse arguments. This path
 * consumes an original finite dyadic; exact fractions and named identities require their owning
 * source policy instead. Neither defaults nor inputs change; independent calls are reentrant.
 */
int numf_inverse_circular_profile_enclosed(const numf_t *source, unsigned profile, size_t working,
                                            size_t precision, numf_t **result);

/**
 * @brief Evaluate one guarded public mathematical operation from its original borrowed sources.
 * @param context Borrowed operation-specific inputs, unchanged and valid throughout refinement.
 * @param precision Valid non-zero working significant precision for this evaluation.
 * @return Independent numerical owner released with num_destroy(), or invalid with the operation's
 * failure errno. No input owner is consumed; no context address is retained. Independent calls are reentrant.
 */
typedef number_t (*num_math_work_t)(const void *context, size_t precision);

/**
 * @brief Refine owning mathematical evaluations until their requested roundings agree.
 * @param context Borrowed operation-specific sources, unchanged and never retained beyond this call.
 * @param precision Valid non-zero requested result precision.
 * @param evaluate Required work callback, invoked sequentially at growing guarded precision.
 * @return Independent owner released with num_destroy(), or invalid with EINVAL/ENOMEM/EOVERFLOW
 * or the callback's domain error. Every retry starts from the same original sources; temporary answers
 * are released. Ordinary exact results retain exact storage; shared constants materialise precision
 * snapshots. Two NaN coordinates count as stable only within refinement; every finite companion
 * coordinate must independently agree. Public NaN equality remains false. Agreement is an experimental refinement policy,
 * not a universal correct-rounding certificate. Defaults are unchanged and independent calls are reentrant.
 */
number_t num_refine_math(const void *context, size_t precision, num_math_work_t evaluate);

/**
 * @brief Refine original mathematical inputs using a caller-selected initial guard budget.
 * @param context Borrowed callback context, unchanged and retained only during this call.
 * @param precision Valid requested final significant precision.
 * @param extra Positive initial extra significant bits; doubled after every non-agreeing pass.
 * @param evaluate Callback returning an independent owner at the supplied working precision.
 * @return Independent public owner released with num_destroy(), or invalid with errno set after
 * invalid arguments, allocation, range or callback failure. Two independently widened results must
 * agree after final rounding; this experimental agreement policy is the same as num_refine_math().
 * Original sources and defaults remain unchanged, callback owners are released, and independent
 * contexts are reentrant. A smaller initial budget changes work selection, not the acceptance rule.
 */
number_t num_refine_math_guarded(const void *context, size_t precision, size_t extra, num_math_work_t evaluate);

/**
 * @brief Preserve a mixed exact/dyadic polynomial source before final component rounding.
 * @param source_value Borrowed valid numerical source, unchanged and never retained; callers validate it first.
 * @param degree Non-negative polynomial order passed unchanged to evaluate.
 * @param evaluate Required callback borrowing its exact argument and returning an independent exact owner.
 * The callback must not consume the argument, retain its address or change default precision.
 * @param precision Valid significant-bit budget for the two final floating components.
 * @param[out] handled Required flag, set true only for one exact coordinate and one ordinary finite dyadic coordinate.
 * @return Independent complex owner released with num_destroy(), invalid with handled=false when inapplicable,
 * or invalid with handled=true and EINVAL/ENOMEM/EOVERFLOW on failure. Applicable evaluation captures
 * the ordinary dyadic as an exact fraction, retaining every source digit until the callback has completed.
 * Named floating components decline and retain their ordinary precision-growing numerical policy.
 * No scratch escapes; immutable sources and separate outputs permit concurrent calls.
 */
number_t num_exact_mixed_polynomial(number_t source_value, unsigned long degree,
                                      number_t (*evaluate)(unsigned long, number_t),
                                      size_t precision, bool *handled);

/**
 * @brief Attempt final rounding of a Cartesian argument with an explicit circular-family enclosure.
 * @param y Borrowed finite ordinate, unchanged and never retained; its sign selects the branch side.
 * @param x Borrowed finite abscissa, unchanged and never retained; signed zero selects the axis quadrant.
 * @param working Valid guarded precision; each input conversion has relative error at most one working ulp.
 * @param precision Smaller requested result precision, established before input conversion.
 * @param[out] result Fresh required destination, changed only to an independent numf_free() owner on success.
 * @return One when both enclosure endpoints round identically, zero for an ambiguous rounding boundary,
 * or minus one with EINVAL/ENOMEM/EOVERFLOW on failure. Retry ambiguity with freshly converted inputs
 * at increased working precision. Scratch never escapes and independent immutable calls are reentrant.
 */
int numf_atan2_enclosed(const numf_t *y, const numf_t *x, size_t working, size_t precision, numf_t **result);

/** @brief Internal finite constants computed from convergent native formulas. */
typedef enum _numf_constant_t {
    NUMF_CONST_PI, /**< pi. */
    NUMF_CONST_LN2, /**< natural logarithm of two. */
    NUMF_CONST_LN10, /**< natural logarithm of ten. */
    NUMF_CONST_E, /**< natural exponential base. */
    NUMF_CONST_2PI, /**< twice pi. */
    NUMF_CONST_PI_2, /**< pi over two. */
    NUMF_CONST_NEG_PI_2, /**< minus pi over two. */
    NUMF_CONST_PI_4, /**< pi over four. */
    NUMF_CONST_3PI_4, /**< three pi over four. */
    NUMF_CONST_PI_6, /**< pi over six. */
    NUMF_CONST_PI_3, /**< pi over three. */
    NUMF_CONST_2_PI, /**< two over pi. */
    NUMF_CONST_INV_E, /**< reciprocal exponential base. */
    NUMF_CONST_NEG_INV_E, /**< negative reciprocal exponential base. */
    NUMF_CONST_INVLN2, /**< reciprocal natural logarithm of two. */
    NUMF_CONST_EULER_MASCHERONI, /**< Euler–Mascheroni constant. */
    NUMF_CONST_PHI, /**< golden ratio. */
    NUMF_CONST_CATALAN, /**< Catalan constant. */
    NUMF_CONST_APERY, /**< Apéry constant. */
    NUMF_CONST_SQRT_HALF, /**< square root of one half. */
    NUMF_CONST_SQRT2, /**< square root of two. */
    NUMF_CONST_SQRT3, /**< square root of three. */
    NUMF_CONST_SQRT2_OVER_TWO, /**< square root of two divided by two. */
    NUMF_CONST_SQRT3_OVER_TWO, /**< square root of three divided by two. */
    NUMF_CONST_SQRT_2PI, /**< square root of twice pi. */
    NUMF_CONST_SQRT_PI, /**< square root of pi. */
    NUMF_CONST_SQRT_PI_OVER_TWO, /**< square root of pi/2. */
    NUMF_CONST_SQRT1ONPI, /**< reciprocal square root of pi. */
    NUMF_CONST_2_SQRTPI, /**< two over the square root of pi. */
    NUMF_CONST_NEG_TWO_OVER_SQRT_PI, /**< minus two over the square root of pi. */
    NUMF_CONST_INV_SQRT_2PI, /**< reciprocal square root of twice pi. */
    NUMF_CONST_LOG_SQRT_2PI, /**< natural logarithm of the square root of twice pi. */
    NUMF_CONST_LN_2PI, /**< natural logarithm of twice pi. */
    NUMF_CONST_PI_SQUARED, /**< pi squared. */
    NUMF_CONST_2PI_CUBED, /**< cube of twice pi. */
    NUMF_CONST_LN_PI, /**< natural logarithm of pi, shared by Beta's exact half-argument identity. */
    NUMF_CONST_NEG_LOG_SQRT_2PI, /**< negative Gaussian log normaliser, the exact log-density maximum. */
    NUMF_CONST_INVLN10, /**< reciprocal natural logarithm of ten, shared by common logarithms. */
    NUMF_CONST_COUNT /**< Exclusive constant bound. */
} numf_constant_t;

/**
 * @brief Inspect an original named constant identity without evaluating its numerical digits.
 * @param value Borrowed finite owner or NULL, unchanged and never retained.
 * @param[out] constant Required destination, changed only when a named identity is present.
 * @return True for a shared descriptor or an owned named snapshot, false for ordinary values or
 * invalid arguments. False leaves the destination and errno unchanged. The identity describes the
 * mathematical source, not a rounded-value comparison. No allocation, ownership transfer or cache
 * synchronisation occurs, and immutable calls are reentrant.
 */
bool numf_constant_identity(const numf_t *value, numf_constant_t *constant);

/**
 * @brief Prove that two named sources are negatives using their existing constant recipes.
 * @param left Borrowed finite source or NULL, unchanged and never retained.
 * @param right Borrowed finite source or NULL, with the same lifetime rules.
 * @return True when catalogue identities and their derivation recipes prove left=-right; false for
 * ordinary values, invalid arguments or an unrecognised relation. No rounded numerical equality is
 * used. Direct recipe indexing follows only bounded alias dependencies; no catalogue scan, allocation,
 * ownership transfer, cache growth or errno change occurs. Independent immutable calls are reentrant.
 */
bool numf_named_opposites(const numf_t *left, const numf_t *right);

/**
 * @brief Invert digamma, trigamma or tetragamma on its strictly monotone positive-argument branch.
 * @param target Borrowed finite target, captured with at most one relative working ulp of uncertainty.
 * Digamma accepts every finite target; trigamma requires a positive target and tetragamma a negative one.
 * @param order Zero, one or two selects the corresponding digamma, trigamma or tetragamma inverse.
 * @param working Valid guarded capture bits, at least 32 and strictly greater than precision.
 * @param precision Requested nearest-even significant bits, unchanged along with all defaults.
 * @param[out] result Fresh required destination, changed only on acceptance to a numf_free() owner.
 * @return One when a monotone residual enclosure rounds unambiguously, zero when more source bits
 * are required, or minus one with EINVAL/EDOM/ENOMEM/EOVERFLOW/ERANGE. Newton steps only locate
 * the root; their slopes do not certify the answer. No source is retained; immutable calls are reentrant.
 */
int numf_polygamma_inverse_enclosed(const numf_t *target, unsigned order, size_t working,
                                      size_t precision, numf_t **result);

/**
 * @brief Invert positive real Gamma or log Gamma on either side of their unique minimum.
 * @param target Borrowed finite target with at most one relative working ulp of capture uncertainty.
 * Gamma targets must be positive and at least Gamma's minimum; log-Gamma targets must be at least
 * the corresponding logarithmic minimum. The native minimum enclosure decides the real domain.
 * @param selector Bit zero selects the smaller positive root; bit one selects a log-Gamma target.
 * Values zero through three select those Gamma branches; four selects increasing inverse factorial,
 * subtracting one from the enclosed root before final rounding. Other values and non-real branches
 * are unsupported.
 * @param working Valid guarded capture precision, at least 32 and strictly above precision.
 * @param precision Requested nearest-even significant bits; source and defaults remain unchanged.
 * @param[out] result Fresh required destination, changed only on acceptance to a numf_free() owner.
 * @return One for an accepted monotone root enclosure, zero for an unresolved source/domain/rounding
 * interval, or minus one with EINVAL/EDOM/ENOMEM/EOVERFLOW/ERANGE. Immutable growing turning-point
 * generations are shared permanently; no source or temporary workspace escapes into them. Newton
 * slopes locate iterates and never replace the independent final residual proof. Calls are reentrant.
 */
int numf_gamma_inverse_enclosed(const numf_t *target, unsigned selector, size_t working,
                                  size_t precision, numf_t **result);

/**
 * @brief Select a closed circular result from a recorded named-angle identity.
 * @param value Borrowed finite source, unchanged and never retained; ordinary values decline.
 * @param operation Valid elementary operation; non-circular operations decline.
 * @param precision Valid requested effective precision for an inexact algebraic result.
 * @param[out] handled Required destination, false for a declined identity and true for a result or pole.
 * @return Independent numerical handle released with num_destroy(), or invalid on decline or
 * EINVAL/EDOM/ENOMEM/EOVERFLOW. Exact rational results retain exact storage; inexact results use
 * the requested precision and retain a catalogue identity where available. The calling thread's public
 * scope owns any new result. No source or default changes, and immutable calls are reentrant.
 */
number_t numf_named_circular(const numf_t *value, numf_math_t operation, size_t precision, bool *handled);

/**
 * @brief Create an independent exact Stirling coefficient B_(2n)/(2n(2n-1)).
 * @param index Positive coefficient order, no greater than INT_MAX/2.
 * @return Exact owner released with num_destroy(), or invalid with EINVAL/ENOMEM/EOVERFLOW.
 * A synchronised process-lifetime cache retains its own exact coefficient owners. The initial bounded
 * integer seeds and later independent numerator recovery supply the same exact fractions. The
 * returned clone honours the calling thread's scope and never exposes a mutable cache address.
 */
number_t numf_stirling_coefficient(size_t index);

/**
 * @brief Evaluate unrounded real Gamma work for a shared family composition.
 * @param x Borrowed finite non-pole source with at most one relative working ulp of capture uncertainty.
 * @param precision Valid working significant precision of at least 32 bits, unchanged along with the source and defaults.
 * @param[out] error Required exponent of an absolute error radius 2^error, assigned on success.
 * @return Independent working owner released with numf_free(), or NULL with EDOM/ENOMEM/EOVERFLOW/ERANGE.
 * Positive arguments share Stirling coefficients; negative arguments share fractional reflection.
 * The caller retains final rounding and resource checks. No source is retained; immutable calls are reentrant.
 */
numf_t *numf_gamma_value_work(const numf_t *x, size_t precision, __int128 *error);

/**
 * @brief Evaluate unrounded log(abs(Gamma(x))) for shared Gamma-family reconstruction.
 * @param x Borrowed finite non-pole source with at most one relative working ulp of capture uncertainty.
 * @param precision Valid guarded working significant precision; source and defaults remain unchanged.
 * @param[out] negative_gamma Required destination for Gamma's sign, assigned on success.
 * @param[out] error Required exponent of an absolute logarithmic error radius, assigned on success.
 * @return Independent working owner released with numf_free(), or NULL with EDOM/ENOMEM/EOVERFLOW/ERANGE.
 * No reference engine is used and no source is retained. Zero log-Gamma values require the caller's
 * ordinary input-capture radius; this work helper's exact integer branch has zero arithmetic error.
 * Independent immutable calls are reentrant.
 */
numf_t *numf_lgamma_value_work(const numf_t *x, size_t precision, bool *negative_gamma, __int128 *error);

/**
 * @brief Borrow an immutable Stirling coefficient rounded to at least the requested precision.
 * @param index Positive coefficient order, no greater than INT_MAX/2; the caller validates this bound.
 * @param precision Valid significant binary precision, established by the enclosing family caller.
 * @return Process-lifetime borrowed coefficient B_(2n)/(2n(2n-1)), or NULL with allocation/range failure.
 * Exact recovery and enclosed finite construction share synchronised cache generations. Requests may
 * grow precision without invalidating previous views. Never release or mutate this owner; nothing
 * scope-owned escapes and independent immutable calls are reentrant.
 */
const numf_t *numf_stirling_borrow(size_t index, size_t precision);

/**
 * @brief Borrow one immutable differentiated Gamma coefficient at growing precision.
 * @param index Positive Bernoulli index, within INT_MAX/2, established by the caller.
 * @param order Derivative order from zero through sixteen. Orders above two divide the differentiated
 * coefficient by (order-1)!; the lower three retain their ordinary digamma-family scaling.
 * @param precision Valid required significant bits.
 * @return Process-lifetime immutable finite owner, or NULL with ENOMEM/EOVERFLOW. Never mutate or free
 * it. Exact midpoint recovery uses the original rational coefficient; every wider generation is rebuilt
 * from that source. Cache locks are acquired in differentiated-family then Bernoulli order. Old
 * generations remain valid across growth; no mutable or scope-owned storage escapes. Real and Cartesian
 * families share this declaration without including another module's private implementation header.
 */
const numf_t *numf_polygamma_coefficient_borrow(size_t index, unsigned order, size_t precision);

/**
 * @brief Preserve an exact dyadic fractional distance for real or complex Gamma-family reflection.
 * @param x Borrowed non-zero non-integral finite argument; its sign is ignored for the distance.
 * @param precision Required working bits; capture retains at least all of x's stored precision.
 * @param[out] negative_gamma Required destination receiving the sign of Gamma(-abs(x)).
 * @param[out] upper_half Optional destination, true when the fractional part of abs(x) is at least one half.
 * @return Independent distance min(frac(abs(x)),1-frac(abs(x))) in (0,1/2], released with numf_free(),
 * or NULL with EDOM/ENOMEM/EOVERFLOW. The parity of floor(abs(x)) is read directly from its word view;
 * no potentially large integer conversion or subtraction of neighbouring large values is needed.
 * Inputs and defaults remain unchanged, no scratch escapes and immutable calls are reentrant.
 */
numf_t *numf_reflection_distance(const numf_t *x, size_t precision, bool *negative_gamma, bool *upper_half);

/**
 * @brief Reduce a materialised finite dyadic modulo two without discarding its original period parity.
 * @param source Borrowed finite captured value, unchanged and never retained; growing originals must
 * be captured first. Its complete stored bits, rather than a shorter working approximation, are used.
 * @return Independent numf_free() owner in (-2,2), with the original sign and physical precision,
 * or NULL with EINVAL/EDOM/ENOMEM/EOVERFLOW. Exact integer and half-integer residues remain exact;
 * zero retains the source sign. The result is a numeric capture without a growing named identity.
 * Large integer exponents require no exponent-sized integer conversion. Work follows the current
 * workspace and must be captured or escaped before expiry. Defaults and host mode are unchanged;
 * immutable source calls with independently owned results are reentrant.
 */
numf_t *numf_periodic_two(const numf_t *source);

/**
 * @brief Evaluate paired pi-scaled trigonometric work after exact captured dyadic period reduction.
 * @param source Borrowed materialised finite argument, unchanged and never retained. Its complete
 * captured digits determine parity and fractional distance; growing originals must be captured first.
 * @param precision Guarded significant work bits from32 through65536, unchanged with the caller's defaults.
 * @param[out] sine_result Required fresh destination assigned independent sin(pi*source) work on success.
 * @param[out] cosine_result Required distinct fresh destination assigned independent cos(pi*source) work.
 * @return True after assigning both numf_free() owners, false with EINVAL/EDOM/ENOMEM/EOVERFLOW/ERANGE,
 * leaving both destinations unchanged. Integer/half-integer values retain exact zeros and units;
 * sine's integer zero follows the source sign, while cosine's half-integer zero is positive.
 * Other values reduce below a quarter turn, preserving small complementary coordinates. The caller
 * propagates original capture uncertainty and the enclosing family's work-error policy; this helper
 * alone does not certify final public rounding. Scratch follows the current workspace and must be
 * captured or escaped before expiry. Sources, defaults and host mode are unchanged; calls are reentrant.
 */
bool numf_sincos_pi_work(const numf_t *source, size_t precision, numf_t **sine_result, numf_t **cosine_result);

/**
 * @brief Borrow the exact integer coefficients of a consecutive rising-factorial block.
 * @param length Positive polynomial degree, with length*block and length*(block+1) fitting LONG_MAX.
 * @param block Non-negative block index; factor offsets start at length*block.
 * @return Process-lifetime immutable array of length+1 exact Number integer handles, or NULL with
 * ENOMEM/EOVERFLOW on cache or arithmetic failure. Entry d is the coefficient of x^d in the product
 * of x+length*block+j for j=0..length-1. Never mutate or destroy a borrowed coefficient. Real and
 * complex Gamma-family kernels share this synchronised cache; no source-dependent value or scratch
 * address is retained. Callers establish the documented size bounds before entry; immutable reads
 * with independent destinations are reentrant and source/default precision remains unchanged.
 */
const number_t *numf_rising_block(size_t length, size_t block);


/**
 * @brief Attempt real gamma or real log-gamma rounding from propagated error endpoints.
 * @param x Borrowed materialised finite source, unchanged and never retained; source capture may have
 * at most one relative working ulp of uncertainty.
 * @param logarithmic True for the real logarithm of gamma, false for gamma itself. Negative gamma
 * values are outside the real logarithm's domain and fail with EDOM.
 * @param working Guarded significant bits, at least 32 and strictly above precision.
 * @param precision Valid final significant bits with nearest-even rounding.
 * @param[out] result Required fresh destination, changed only on success; release with numf_free().
 * @return One for agreeing endpoint roundings, zero for ambiguity or capture onto a pole, minus one
 * with EINVAL/EDOM/ENOMEM/EOVERFLOW/ERANGE. The caller rejects poles proved from the original source
 * and handles exact positive integer identities separately. Negative non-integral arguments use exact
 * dyadic fraction reduction before reflection. No scratch or mutable cache address escapes; independent
 * calls are reentrant and defaults remain unchanged.
 */
int numf_gamma_enclosed(const numf_t *x, bool logarithmic, size_t working, size_t precision, numf_t **result);

/**
 * @brief Enclose a real beta quotient using the shared native Gamma-family work.
 * @param a Borrowed finite first source with at most one relative working ulp of capture uncertainty.
 * @param b Borrowed finite second source with the same capture contract, unchanged and never retained.
 * @param sum Independently captured mathematical a+b, with the same relative capture bound.
 * @param logarithmic True to round the combined real log-Beta directly; false for ordinary Beta.
 * @param working Guarded significant precision, at least 32 and strictly greater than precision.
 * @param precision Valid final significant precision for nearest-even rounding.
 * @param[out] result Required fresh destination, changed only after acceptance; release with numf_free().
 * @return One for agreeing rounded enclosure endpoints, zero for ambiguity or capture onto a pole,
 * minus one with EINVAL/EDOM/ENOMEM/EOVERFLOW/ERANGE. The public caller handles proved original poles
 * and exact cancellations. Intermediate Gamma overflow retries through logarithmic reconstruction.
 * No scratch escapes; defaults remain unchanged and independent immutable calls are reentrant.
 */
int numf_beta_enclosed(const numf_t *a, const numf_t *b, const numf_t *sum, bool logarithmic,
                       size_t working, size_t precision, numf_t **result);

/**
 * @brief Attempt bounded unit-density or arcsine-density identities without Gamma work.
 * @param x Borrowed original finite coordinate, unchanged and never retained; named values decline.
 * @param a Borrowed original finite first shape; its exact stored bits determine the identity.
 * @param b Borrowed original finite second shape, unchanged and never retained.
 * @param logarithmic True for log density, false for density. The arcsine path currently handles density only.
 * @param precision Valid requested significant bits, or zero to infer the greatest ordinary stored
 * source precision without separate metadata queries. Exact unit densities accept every valid budget;
 * the arcsine interval requires53 bits, exact eligible binary64 x in[2^-400,1), and nearest host mode.
 * @param[out] result Required fresh destination, changed only on acceptance; release with numf_free().
 * @return One for a certified independent work owner, zero for a declined/ambiguous identity,
 * or minus one with EINVAL/ENOMEM/EOVERFLOW. Uniform results require0<x<1; unsupported endpoints decline.
 * No source/default/host-mode change occurs. Ordinary workspace escape/publication remains the
 * caller's responsibility; immutable calls are reentrant.
 */
int numf_beta_density_short(const numf_t *x, const numf_t *a, const numf_t *b,
                             bool logarithmic, size_t precision, numf_t **result);

/**
 * @brief Enclose a real differentiated Gamma-family result before final nearest-even rounding.
 * @param x Borrowed finite capture of the original source, unchanged and never retained.
 * @param order Zero for digamma, one for trigamma or two for tetragamma.
 * @param working Valid guarded working bits, at least32 and strictly greater than precision.
 * @param precision Valid requested significant result bits.
 * @param[out] result Required destination, changed only on acceptance; release its independent owner with numf_free().
 * @return One when both mathematical error endpoints round identically; zero on ambiguous rounding
 * or a capture rounded onto a pole, so the caller recaptures the original source at wider precision;
 * minus one with EINVAL/ENOMEM/EOVERFLOW/ERANGE on failure. The caller establishes actual poles before
 * conversion. Native recurrence, Bernoulli coefficients and exact fractional reflection retain no
 * mutable cache or scratch addresses. Defaults remain unchanged and immutable calls are reentrant.
 */
int numf_polygamma_enclosed(const numf_t *x, unsigned order, size_t working,
                              size_t precision, numf_t **result);

/**
 * @brief Enclose a real Gamma logarithmic derivative of order at least three.
 * @param x Borrowed finite capture, unchanged and never retained; the caller rejects exact poles.
 * @param order Derivative order, at least three; no arbitrary upper-order limit is imposed.
 * @param working Valid guarded precision, at least 32 and strictly greater than precision.
 * @param precision Valid requested nearest-even significant result bits.
 * @param[out] result Fresh required destination, changed only to a numf_free() owner on acceptance.
 * @return One for agreeing error endpoints, zero for ambiguous rounding or capture onto a pole,
 * or minus one with EINVAL/ENOMEM/EOVERFLOW/ERANGE. Positive recurrence and differentiated Bernoulli
 * terms share the Gamma family's coefficient source. Negative fractional decomposition retains an
 * absolute cancellation radius. Original sources must be recaptured on retry. Defaults remain unchanged,
 * no scratch escapes and independent immutable calls are reentrant.
 */
int numf_polygamma_order_enclosed(const numf_t *x, unsigned order, size_t working,
                                    size_t precision, numf_t **result);

/** @brief Borrow an immutable cached generation at no less than the requested precision.
 * @param constant Valid finite identity. @param precision Non-zero required bits.
 * @return Borrowed value of process lifetime, or NULL on input/allocation/range failure.
 * Growth retains older generations so concurrent borrowed views stay valid. Total retained digits
 * are geometrically bounded by the largest generated precision. The cache is synchronised.
 */
const numf_t *numf_constant_borrow(numf_constant_t constant, size_t precision);

/**
 * @brief Recognise a discrete elementary limit of a non-finite original real source.
 * @param operation Valid elementary operation identity.
 * @param value Borrowed live floating source, unchanged and never retained.
 * @param[out] literal Required destination assigned a semantic zero, unit, infinity or NaN recipe on success.
 * @return True for a recognised discrete limit. False leaves the destination unchanged for finite input,
 * complex continuations or non-discrete constants, and preserves errno; invalid arguments set EINVAL.
 * No digits, numerical owner, cache generation or host/default precision change is involved. The returned
 * recipe is independent of its source and immutable calls are reentrant.
 */
bool numf_elementary_literal(numf_math_t operation, const numf_t *value, numf_literal_t *literal);

/**
 * @brief Select a discrete elementary limit from a previously inspected numerical classification.
 * @param operation Valid elementary identity.
 * @param classification Source classification; finite inputs decline and invalid inputs are rejected.
 * @param negative Source sign, ignored for quiet NaN.
 * @param[out] literal Required recipe destination, written only for a recognised discrete limit.
 * @return True for a zero, unit, infinity or NaN limit; false with unchanged destination and errno for
 * finite sources, complex continuations or finite constants. Invalid arguments set EINVAL. The caller
 * retains the original source and precision policy. No allocation, cache or environment changes occur;
 * independent classification queries are reentrant.
 */
bool numf_elementary_literal_parts(numf_math_t operation, numf_class_t classification, bool negative,
                                    numf_literal_t *literal);

/**
 * @brief Evaluate an elementary real function using guarded precision refinement.
 * @param op Valid elementary identity, selected without parsing function names.
 * @param value Borrowed live floating input; all finite source bits remain available during cancellation.
 * @param precision Valid non-zero binary result budget.
 * @return Independent owner released with numf_free(), or NULL with EINVAL/EDOM/ENOMEM/EOVERFLOW.
 * NaN and signed infinity use explicit limits; real-domain failures require the complex layer.
 * Reduced exponential and circular kernels first try
 * explicit rounding enclosures; other paths retain successive guarded roundings without a universal
 * correct-rounding proof. Inputs are unchanged and independent calls are reentrant.
 */
numf_t *numf_elementary(numf_math_t op, const numf_t *value, size_t precision);

/**
 * @brief Obtain an independent elementary constant with a precision-growing internal cache.
 * @param constant Valid constant identity. @param precision Non-zero binary result budget.
 * @return Owner released with numf_free(), or NULL with EINVAL/ENOMEM/EOVERFLOW. No cache address escapes.
 * Calls are synchronised, inputs/default precision are unchanged, and independent owners may outlive one another.
 */
numf_t *numf_constant_work(numf_constant_t constant, size_t precision);

/**
 * @brief Enclose one real Gaussian density, log density or selected inverse before final rounding.
 * @param x Borrowed finite original-source capture with at most one relative working ulp of uncertainty.
 * @param operation Zero for density, one for log density, two for density inverse or three for log-density inverse.
 * @param working Valid guarded significant bits, at least 32 and strictly greater than precision.
 * @param precision Valid final nearest-even significant precision.
 * @param[out] result Required fresh destination, changed only after acceptance; release with numf_free().
 * @return One for agreeing rounded enclosure endpoints, zero on ambiguity or an unresolved inverse
 * endpoint, or minus one with EINVAL/EDOM/ENOMEM/EOVERFLOW/ERANGE. The public family resolves proved
 * normalisation identities and promotes real-domain failures to their principal complex continuations.
 * Source/defaults remain unchanged, no scratch escapes and immutable independent calls are reentrant.
 */
int numf_normal_enclosed(const numf_t *x, unsigned operation, size_t working,
                          size_t precision, numf_t **result);

/**
 * @brief Round an ordinary dyadic Gaussian log density directly from its exact square.
 * @param input Borrowed ordinary finite view, unchanged and never retained; named identities are excluded by the caller.
 * @param precision Valid requested significant binary precision; magnitudes below eight enter this path.
 * @param[out] result Required destination assigned only an accepted independent numf_free() owner.
 * @return One for a proved common endpoint rounding, zero outside the bounded range or at an ambiguous
 * midpoint, and minus one with ENOMEM/EOVERFLOW on failure. No source or temporary workspace escapes;
 * hardware rounding modes do not affect the integer calculation. Immutable calls are reentrant.
 */
int numf_normal_logpdf_dyadic(const numf_view_t *input, size_t precision, numf_t **result);

/**
 * @brief Round both Cartesian log-density components from bounded exact short dyadic sources.
 * @param real Borrowed ordinary exact stored real view, unchanged and never retained; named sources are excluded.
 * @param imaginary Borrowed ordinary exact stored imaginary view with the same lifetime; may equal real.
 * @param precision Requested significant bits, at most106; larger requests decline without changing outputs.
 * @param[out] real_result Fresh required destination for an independent numf_free() owner on acceptance.
 * @param[out] imaginary_result Fresh distinct required destination for an independent numf_free() owner.
 * @return One after both final coordinates are proved and assigned, zero for unsupported input shapes
 * or uncertain rounding, or minus one with ENOMEM/EOVERFLOW. Source components have at most two words,
 * magnitude below8 and binary scale at least-120 (one word and-60 through53 bits). Exact products
 * and a normaliser enclosure
 * decide final rounding. Signed imaginary zero survives; scratch never escapes and immutable calls are reentrant.
 */
int numf_normal_logpdf_cartesian_short(const numf_view_t *real, const numf_view_t *imaginary,
                                      size_t precision, numf_t **real_result, numf_t **imaginary_result);

/**
 * @brief Enclose the non-negative inverse Gaussian log density for bounded ordinary dyadics.
 * @param input Borrowed ordinary finite view, unchanged; the caller excludes named mathematical identities.
 * @param precision Valid requested significant bits, at most 512 for this bounded path.
 * @param[out] result Required destination assigned only an accepted independent numf_free() owner.
 * @return One for agreeing enclosure endpoints, zero for a wider source, range, non-nearest hardware
 * mode or ambiguous rounding, and minus one with ENOMEM/EOVERFLOW on failure. A binary64 root candidate
 * uses exact squared midpoint boundaries; wider values use a normalised root enclosure or exact remainder. Source/defaults
 * remain unchanged, no scratch escapes, and immutable calls are reentrant.
 */
int numf_normal_logpdfinv_short(const numf_view_t *input, size_t precision, numf_t **result);

/**
 * @brief Round a positive real square-root enclosure using an exact bounded integer remainder.
 * @param source Borrowed canonical finite dyadic centre, unchanged and never retained.
 * @param error Exponent E of a proved absolute radius 2^E around the centre.
 * @param precision Valid requested significant binary bits; this bounded path supports 65 through 512.
 * @param[out] result Required destination changed only after accepting an independent numf_free() owner.
 * @return One when the remainder proves a common nearest-even rounding, zero for an unsupported
 * budget or unresolved enclosure, and minus one with EINVAL/EDOM/ENOMEM/EOVERFLOW on failure.
 * Negative centres fail with EDOM; zero or insufficiently separated positive centres decline.
 * The caller retains a wider fallback. Scratch is automatic, no source is retained, defaults and
 * hardware rounding modes remain unchanged, and immutable independent calls are reentrant.
 */
int numf_sqrt_enclosed_view(const numf_view_t *source, __int128 error, size_t precision, numf_t **result);

/** @brief Create a finite copy of an exact signed native integer.
 * @param n Integer to capture. @param precision Required significant bits.
 * @return Owner released with numf_free(), or NULL on allocation/range failure; no source is retained.
 */
numf_t *numf_small(long n, size_t precision);

/** @brief Scale and optionally negate an immutable dyadic value.
 * @param x Borrowed owner. @param shift Exact binary exponent increment.
 * @param negate Reverse the sign if true. @param precision Required significant bits.
 * @return Owner released with numf_free(), or NULL on range/allocation failure; reentrant.
 */
numf_t *numf_scaled(const numf_t *x, int64_t shift, bool negate, size_t precision);

/** @brief Compare immutable finite values without allocating.
 * @param x Borrowed first owner. @param y Borrowed second owner.
 * @return Minus one, zero or one; signed zeros compare equal and inputs are unchanged.
 * Invalid input or failed constant materialisation returns zero with errno set; callers must supply live
 * finite owners. Leading exponents and aligned word spans are compared without allocating ordinary values.
 */
int numf_order(const numf_t *x, const numf_t *y);

/**
 * @brief Compare two validated finite views without constructing owners or aligned integer copies.
 * @param left Borrowed non-NULL dyadic view with normalised words, unchanged and never retained.
 * @param right Borrowed view with the same preconditions; zero count permits NULL word storage.
 * @return Minus one, zero or one according to exact signed order; signed zeros compare equal.
 * Source scales and significant lengths need not match. No allocation, failure, errno or host-mode
 * change occurs for valid views. Their owners must remain live throughout independent read-only calls.
 */
int numf_order_views(const numf_view_t *left, const numf_view_t *right);

/** @brief Read the leading binary exponent without narrowing it.
 * @param x Borrowed owner. @return Scale plus bit count, or INT64_MIN for zero or failed named materialisation.
 * Ordinary owners allocate nothing; a shared named snapshot may grow and retain its allocation/range errno.
 */
__int128 numf_top(const numf_t *x);

/**
 * @brief Round a captured finite dyadic value to its nearest exact integer, with ties to even.
 * @param x Borrowed live finite owner, unchanged and never retained. Named values use their
 * current materialised capture; callers needing symbolic precision regeneration capture first.
 * @return Independent exact Number owner released with num_destroy(), or invalid with
 * EINVAL/ENOMEM/EOVERFLOW for an invalid source, allocation or exponent failure. A rounded
 * magnitude through2^64 is extracted directly from canonical word views; larger results retain
 * arbitrary-width integer work. Signed zeros become exact zero. Ordinary scopes apply;
 * defaults/host rounding stay unchanged and immutable sources permit reentrant calls.
 */
number_t numf_nearest_integer(const numf_t *x);

/**
 * @brief Compare canonical finite values including the sign of zero, without allocating.
 * @param left Borrowed finite owner or NULL, unchanged and never retained.
 * @param right Borrowed finite owner or NULL, unchanged and never retained.
 * @return True for identical canonical sign, scale and words; false for differing or absent owners.
 * Stored precision alone does not distinguish equal values. Constant materialisation may fail with
 * errno set; ordinary materialised operands allocate nothing. Immutable comparisons are reentrant.
 */
bool numf_same_rounding(const numf_t *left, const numf_t *right);

/**
 * @brief Attempt bounded circular or hyperbolic pairs with explicit fixed-grid enclosures.
 * @param x Borrowed finite source, unchanged; the reduced interval is2^-17<=|x|<=1.
 * At32–256 result bits the moderate interval1<|x|<8 is also attempted.
 * @param hyperbolic True for sinh/cosh, false for sin/cos.
 * @param precision Valid requested significant precision.
 * @param[out] sine Required fresh destination for an independent numf_free() owner.
 * @param[out] cosine Required distinct fresh destination, released likewise.
 * @return One when both enclosure endpoints agree, zero outside the admitted domain or on ambiguity,
 * minus one with EINVAL/ENOMEM/EOVERFLOW on failure. Budgets beyond the bounded coefficient grid decline.
 * Both destinations remain unchanged unless both
 * results succeed. At32–256 result bits,1<|x|<8 also admits signed fixed-grid reconstruction,
 * including explicit hyperbolic growth and the full complementary-root radius where selected.
 * A caller converting an exact source first must retain precision+32+bit_length(precision)
 * significant bits; the paired radius includes that conversion uncertainty. Immutable calls are reentrant.
 */
int numf_reduced_pair(const numf_t *x, bool hyperbolic, size_t precision, numf_t **sine, numf_t **cosine);

/**
 * @brief Obtain the proved relative-error budget of a shared circular or hyperbolic work factor.
 * @param input_top Exact source's binary top exponent, or INT64_MIN for zero.
 * @param output_top Computed factor's binary top exponent, or INT64_MIN for zero.
 * @param hyperbolic True for sinh/cosh, false for sin/cos.
 * @param working Valid positive significant precision used by the paired work kernel.
 * @return Positive error exponent for numf_round_relative(), or zero for an unsupported source interval,
 * unresolved output zero or unrepresentable bound. Allocates nothing, transfers no ownership and is reentrant.
 * A source captured from an exact rational must retain working significant bits. Moderate circular factors
 * include their absolute-to-relative cancellation loss; hyperbolic reconstruction retains a relative bound.
 * Moderate sources require binary-scaled paired work or guarded cosine-only reconstruction; callers using
 * pi-based reduction must decline this certificate and account for their separate reduction error.
 */
unsigned numf_pair_error_bits(__int128 input_top, __int128 output_top, bool hyperbolic, size_t working);

/** @brief Release an array of local finite owners and clear every entry.
 * @param values Writable owner array. @param count Its length.
 * @return Nothing; NULL entries are harmless and independent arrays are reentrant.
 */
void numf_clear(numf_t **values, size_t count);

/**
 * @brief Attempt an enclosed small real error-function polynomial before general finite work.
 * @param source Borrowed original finite dyadic with abs(source)<1/2, unchanged and not retained.
 * @param complement True for erfc, false for erf.
 * @param precision Requested nearest-even significant bits. Bounded polynomials support at most1024;
 * tinier arguments use a linear bound or a rapidly contracting entire series at larger precisions.
 * @param[out] result Required fresh destination assigned an independent numf_free() owner on acceptance.
 * @return One for common endpoint rounding, zero outside the supported grid or at an unresolved
 * midpoint, minus one with EINVAL/ENOMEM/EOVERFLOW. Exact factorial digits and native growing
 * constants supply every coefficient; defaults and host mode are unchanged. Calls are reentrant.
 */
int numf_error_short(const numf_t *source, bool complement, size_t precision, numf_t **result);

/**
 * @brief Evaluate native real erf/erfc work and a conservative absolute error budget.
 * @param source Borrowed finite source with at most one relative working ulp of capture uncertainty,
 * unchanged and never retained. Wider retries must recapture the original exact or named source.
 * @param complement True for erfc, false for erf.
 * @param precision Valid working significant bits of at least32, at most LONG_MAX.
 * @param target Valid final precision, no greater than precision; determines useful tail truncation.
 * @param[out] error Required absolute radius exponent2^error, or INT64_MIN for structural exact cases.
 * @return Independent working numf_free() owner, or NULL with EINVAL/ENOMEM/EOVERFLOW/ERANGE.
 * No intermediate public value is published. The caller retains final endpoint rounding, range and
 * resource policy; defaults and host mode remain unchanged. Independent immutable calls are reentrant.
 */
numf_t *numf_error_work(const numf_t *source, bool complement, size_t precision, size_t target,
                        __int128 *error);

/**
 * @brief Share one real forward-error evaluation and its derivative's exponential work.
 * @param source Borrowed finite source with at most one relative working ulp of capture uncertainty,
 * unchanged and never retained; exact or named sources must be recaptured on wider retries.
 * @param complement True for erfc and its negative derivative, false for erf and its positive derivative.
 * @param precision Guarded significant work budget of at least32 bits.
 * @param target Final forward target budget, positive and no greater than precision.
 * @param[out] error Required destination for the forward absolute radius exponent, as in numf_error_work().
 * @param[out] slope Required fresh slot assigned an independent numf_free() derivative approximation
 * only on successful forward work. The caller must bound its relative error before root certification;
 * for squared arguments below8192 the square/exponential/product allowance is below2^(-precision+24).
 * @return Independent forward numf_free() owner, or NULL with EINVAL/ENOMEM/EOVERFLOW/ERANGE,
 * preserving slope on failure. Both owners must be captured or escaped before their workspace returns.
 * No public intermediate, source mutation, default change or retained scratch occurs; immutable calls
 * with separate destinations are reentrant. An unrepresentable derivative may fail despite a rounded unit forward value.
 */
numf_t *numf_error_slope_work(const numf_t *source, bool complement, size_t precision, size_t target,
                               __int128 *error, numf_t **slope);

/**
 * @brief Attempt an enclosed native short inverse before general finite refinement.
 * @param target Borrowed complete ordinary dyadic source, unchanged and never retained.
 * @param complement True for inverse erfc, false for inverse erf.
 * @param precision Requested nearest-even significant budget through53 bits.
 * @param[out] result Required fresh destination assigned a numf_free() owner only on acceptance.
 * @return One for common interval rounding, zero for unsupported or ambiguous work, minus one
 * with EINVAL/ENOMEM/EOVERFLOW. Analytic coefficient and tail bounds precede final integer rounding;
 * inputs, defaults and host mode remain unchanged. Independent immutable calls are reentrant.
 */
int numf_error_inverse_short(const numf_t *target, bool complement, size_t precision, numf_t **result);

/**
 * @brief Inspect the native complementary centre and absolute radius used by short inverse work.
 * @param input Finite native point in[5,100], unchanged.
 * @param[out] value Required fresh destination for the approximate positive complement.
 * @param[out] radius Required distinct destination for its positive absolute-error allowance.
 * @return True on successful finite work, false for invalid arguments or range failure. No owner is
 * allocated or retained. This controlled regression view shares the implementation's own declaration;
 * defaults and host mode remain unchanged and separate destinations permit independent calls.
 */
bool numf_error_complement_native(long double input, long double *value, long double *radius);

/**
 * @brief Attempt an enclosed real inverse using the original target capture.
 * @param target Borrowed finite captured original target, unchanged and never retained.
 * @param complement True for inverse erfc, false for inverse erf.
 * @param exact True for a complete original dyadic source; false allows one relative work ulp of
 * capture uncertainty. Wider retries must recapture the original exact or named value.
 * @param working Guarded significant precision above precision and at least32 bits.
 * @param precision Requested final nearest-even significant budget.
 * @param[out] result Required fresh destination assigned a numf_free() owner only on acceptance.
 * @return One for common root-enclosure rounding, zero for unresolved rounding, minus one with
 * EINVAL/EDOM/ENOMEM/EOVERFLOW/ERANGE. The finite real open domain is supported; endpoints fail
 * with ERANGE and non-real continuation belongs to numc. Native seeds never supply accepted digits
 * without a bounded forward residual. Defaults and host mode remain unchanged; immutable calls
 * with separate destinations are reentrant and no scratch escapes.
 */
int numf_error_inverse_work(const numf_t *target, bool complement, bool exact, size_t working,
                              size_t precision, numf_t **result);

/**
 * @brief Replace a local finite owner after successful construction of its replacement.
 * @param value Required writable owner address; its old value may be NULL.
 * @param replacement Newly owned replacement, consumed on success; may be NULL to signal construction failure.
 * @return True after releasing the old owner, or false for a NULL replacement, retaining the old owner.
 * Release the eventual owner with numf_free(). No scratch escapes; independent addresses are reentrant.
 */
bool numf_replace(numf_t **value, numf_t *replacement);

/**
 * @brief Evaluate private numerical work while short-lived finite owners use bounded automatic storage.
 * @param context Borrowed caller state, unchanged except as explicitly arranged by the callback.
 * @return Callback-specific persistent result, or NULL for its reported failure.
 * The callback must pass every escaping finite owner through numf_escape(); an escaping container must
 * own only persistent components. Temporary owners are released normally with numf_free(). The region
 * expires when the enclosing workspace call returns. Nested work reuses that region; threads are independent.
 */
typedef void *(*numf_workspace_callback_t)(void *context);

/**
 * @brief Run private arithmetic with a bounded temporary region and ordinary heap fallback.
 * @param evaluate Required synchronous callback; it must not retain temporary-region addresses.
 * @param context Borrowed callback state; never retained by this function.
 * @return Callback result, preserving its errno; NULL with EINVAL for a NULL callback.
 * Callback-specific persistent results retain their ordinary release function. Exceeding the automatic
 * region uses ordinary allocation/failure handling; no numerical limit or precision is reduced. Nested
 * callbacks share their outer region, and concurrent calls use independent thread-local state.
 */
void *numf_workspace_run(numf_workspace_callback_t evaluate, void *context);

/**
 * @brief Run private arithmetic with an explicitly bounded temporary capacity and ordinary fallback.
 * @param evaluate Required synchronous callback, with the same escape obligations as numf_workspace_run().
 * @param context Borrowed callback state, never retained by this function.
 * @param capacity Automatic temporary bytes, from one through512 KiB. Exceeding this capacity uses
 * ordinary allocation; it never truncates a number or lowers a numerical work limit.
 * @return Callback result and errno, or NULL with EINVAL for an invalid callback or capacity.
 * Nested calls reuse their outer region; independent threads retain separate state. Callback-specific
 * results must acquire persistent ownership before this region expires, exactly as for the default
 * capacity. No numerical source, precision default or host rounding mode changes.
 */
void *numf_workspace_run_sized(numf_workspace_callback_t evaluate, void *context, size_t capacity);

/** @brief Combine a finite value with an exact native constant without first rounding the constant.
 * @param x Borrowed owner. @param n Native operand. @param op Arithmetic column.
 * @param precision Required bits. @return Owner released with numf_free(), or NULL on domain/range/allocation
 * failure; inputs are unchanged and no temporary address escapes.
 */
numf_t *numf_with_long(const numf_t *x, long n, numf_operation_t op, size_t precision);

/**
 * @brief Round a non-negative native-word ratio without constructing integer or floating operands.
 * @param numerator Unsigned value copied for this synchronous call; zero is supported.
 * @param denominator Non-zero unsigned divisor copied for this call.
 * @param precision Required nearest-even significant-bit budget.
 * @return Independent numf_free() owner following the active workspace, or NULL with EDOM for a zero
 * denominator and EINVAL/ENOMEM/EOVERFLOW for an invalid budget or construction failure. Canonical
 * dyadic views retain both exact words until the quotient's final rounding. No global precision or
 * host-mode change occurs, no source address escapes and independent calls are reentrant.
 */
numf_t *numf_word_quotient(uint64_t numerator, uint64_t denominator, size_t precision);

/** @brief Evaluate a real elementary function at an already guarded working precision.
 * @param op Valid function index. @param x Borrowed owner. @param precision Working bits.
 * @return Owner released with numf_free(), or NULL on domain/range/allocation failure; reentrant.
 */
numf_t *numf_eval_work(numf_math_t op, const numf_t *x, size_t precision);

/** @brief Evaluate sine and cosine with shared range reduction.
 * @param x Borrowed owner. @param precision Guarded bits. @param sine Fresh output address.
 * @param cosine Distinct fresh output address. @return True with independent numf_free() owners, or false
 * preserving outputs on allocation/range failure; source is unchanged and no scratch escapes.
 */
bool numf_sincos_work(const numf_t *x, size_t precision, numf_t **sine, numf_t **cosine);

/**
 * @brief Evaluate hyperbolic sine and cosine with shared series or exponential work at guarded precision.
 * @param x Borrowed finite argument, unchanged and never retained.
 * @param precision Valid guarded binary working precision.
 * @param sine Required destination for an independently owned hyperbolic sine, released with numf_free().
 * @param cosine Required distinct destination for an independently owned hyperbolic cosine, released likewise.
 * @return True after publishing both owners, or false on allocation/range failure leaving destinations unchanged.
 * Signed zero is preserved for sine. Scratch expires before return; immutable calls are reentrant.
 */
bool numf_sinhcosh_work(const numf_t *x, size_t precision, numf_t **sine, numf_t **cosine);

/** @brief Evaluate the principal argument of an ordered Cartesian pair.
 * @param y Borrowed ordinate. @param x Borrowed abscissa. @param precision Working bits.
 * @return Owner released with numf_free(), or NULL on allocation/range failure. Signed zeros select the
 * appropriate side of the negative real cut; independent immutable calls are reentrant.
 */
numf_t *numf_atan2_work(const numf_t *y, const numf_t *x, size_t precision);

/**
 * @brief Inspect one concrete finite owner and attempt a certified cumulative fast result.
 * @param source Borrowed live owner; named sources retain their growing-value policy and are declined.
 * @param[out] result Required fresh destination assigned an independent numf_free() owner only on acceptance.
 * @return One on acceptance, zero for unsupported/ambiguous work, minus one with EINVAL/ENOMEM.
 * Exact zero/tiny identities preserve the owner's precision in every host mode; native polynomial and
 * tail work requires nearest rounding. Inputs, defaults and host mode are unchanged, no representation
 * crosses the interface and independent immutable calls are reentrant.
 */
int numf_normal_cdf_short(const numf_t *source, numf_t **result);

/**
 * @brief Attempt bounded density, log-density or inverse work from one concrete floating owner.
 * @param source Borrowed live owner, unchanged and never retained; named and non-finite sources decline.
 * @param operation Density, log-density, density inverse or log-density inverse index from zero through three.
 * @param[out] result Required fresh slot assigned an independent numf_free() owner only on acceptance.
 * @return One after enclosure rounding, zero for unsupported or ambiguous work, minus one with
 * EINVAL/ENOMEM/EOVERFLOW. The source precision is retained. Binary64 density work requires nearest
 * host rounding; the shared word enclosure through106 bits works independently of that mode.
 * Other unsupported sources retain the ordinary refinement path. No defaults or host-mode changes
 * occur, and independent immutable calls are reentrant.
 */
int numf_normal_family_short(const numf_t *source, unsigned operation, numf_t **result);

/**
 * @brief Evaluate twice the imaginary Gaussian integral over one original real coordinate.
 * @param source Borrowed finite coordinate of magnitude at most two and at least2^-17, unchanged.
 * Capture uncertainty must be at most one relative working ulp; unsupported sources are declined.
 * @param working Valid significant work budget from32 through1536 bits.
 * @param[out] result Required fresh slot assigned a numf_free() work owner only on success.
 * @param[out] error Required absolute-radius exponent written only on success.
 * @return One for enclosed erfi(source/sqrt(2)) work, zero outside the admitted region, minus one
 * with EINVAL/ENOMEM/EOVERFLOW/ERANGE. A positive real integer-grid series avoids Cartesian arithmetic.
 * No final public value is published; the caller retains workspace escape and endpoint rounding.
 * Inputs, defaults and host mode remain unchanged; independent immutable calls are reentrant.
 */
int numf_normal_imaginary_work(const numf_t *source, size_t working, numf_t **result, __int128 *error);

/**
 * @brief Evaluate a native negative Gaussian tail and conservative absolute radius for final rounding.
 * @param input Exact finite positive binary64 magnitude in[8,16], unchanged.
 * @param[out] value Required fresh destination for Phi(-input)'s positive centre.
 * @param[out] radius Required distinct fresh destination for its positive absolute-error allowance.
 * @return True for supported finite work, false for invalid arguments or unsupported reduction.
 * Nearest host rounding is a caller precondition. No owner is allocated or retained, no reference
 * digits enter the calculation and independent calls with separate destinations are reentrant.
 */
bool numf_normal_tail_work(double input, long double *value, long double *radius);

/**
 * @brief Evaluate a bounded Gaussian density from its original squared half-argument.
 * @param square Borrowed finite x*x/2 in [1, 256), captured at at least 160 meaningful bits,
 * with no more than one relative 160-bit input ulp of uncertainty; unchanged and never retained.
 * @param[out] result Required fresh slot assigned a numf_free() work owner only on success.
 * @return One for native density work with relative error below 2^-114, zero outside the admitted
 * region, minus one with allocation/range failure. Integer factorial polynomials on a 124-bit grid
 * follow 160-bit binary reduction. The returned 192-bit owner retains the bounded grid approximation;
 * it is not a claim of 192-bit accuracy. The caller owns final rounding and workspace escape.
 * No default or host mode change occurs, and independent immutable calls are reentrant.
 */
int numf_normal_density_pair(const numf_t *square, numf_t **result);

/**
 * @brief Evaluate the positive normal Mills ratio from a native generated Taylor row.
 * @param source Borrowed positive finite source, unchanged; magnitude must lie in [7.5, 16.5].
 * Original source bits are retained before subtracting the nearest integer centre.
 * @param[out] result Required fresh slot assigned an independent numf_free() work owner on acceptance.
 * @return One for Q(source)/phi(source) work with relative error below 2^-114, zero outside the
 * admitted region, minus one with allocation/range failure. Rows are generated once by native
 * enclosed work and stored immutably; no reference digits enter their coefficients. The returned
 * 192-bit owner retains a bounded 124-bit-grid approximation; final rounding and escape belong to
 * the caller. Defaults, inputs and host mode remain unchanged; immutable calls are reentrant.
 */
int numf_normal_mills_pair(const numf_t *source, numf_t **result);
