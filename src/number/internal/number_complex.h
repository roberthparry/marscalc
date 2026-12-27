/**
 * @file number_complex.h
 * @brief Controlled complex ownership built from independent real-only numr components.
 *
 * Number's value layer, the complex implementation and focused tests share these declaration-only
 * operations. Each private numc owner contains two numr values by value, preserving independent integer,
 * fraction or classified floating storage and precision. Neither component is a recursive number complex
 * value. Public callers use number-t.h; concrete control storage remains private.
 *
 * This interface is private to Number and its own verification clients. Other modules use
 * number-t.h or the controlled Number facades in src/internal/.
 *
 */
#pragma once
#if !defined(MARS_NUMBER_COMPLEX_INTERNAL_ACCESS) && \
    (!defined(__INTELLISENSE__) || !defined(__INCLUDE_LEVEL__) || __INCLUDE_LEVEL__ > 0)
#error "Define MARS_NUMBER_COMPLEX_INTERNAL_ACCESS immediately before this header"
#endif

#include <stdbool.h>
#include <stddef.h>

#define MARS_NUMBER_REAL_INTERNAL_ACCESS
#include "number_real.h"

/** @brief Private complex owner, released with numc_free(). */
typedef struct _numc_t numc_t;

/** @brief Real-only owning value handle, defined by number_real.h. */
typedef struct _numr_t numr_t;

/** @brief Semantic discrete floating recipe, defined by number_float.h. */
typedef struct _numf_literal_t numf_literal_t;

/** @brief Read-only component indices; these do not expose the complex owner's layout. */
typedef enum _numc_component_t {
    NUMC_REAL, /**< Real part. */
    NUMC_IMAGINARY, /**< Imaginary part. */
    NUMC_COMPONENT_COUNT /**< Exclusive component-index bound. */
} numc_component_t;

/**
 * @brief Return a reciprocal with independently rounded real and imaginary components.
 * @param source Borrowed live owner, unchanged and never retained; exact components retain their existing policy.
 * @param precision Valid significant binary budget for floating results.
 * @return Independent owner released with numc_free(), or NULL with EINVAL/ENOMEM/EOVERFLOW/ERANGE
 * on invalid arguments, exhausted rounding refinement or allocation failure. Finite floating quotients
 * require an explicit rounding certificate; special values use the existing Cartesian limits.
 * No source storage escapes; immutable independent calls are reentrant and defaults remain unchanged.
 */
numc_t *numc_inverse(const numc_t *source, size_t precision);

/**
 * @brief Attempt certified nearest-even rounding of a Cartesian elementary operation.
 * @param value Borrowed live Cartesian input, unchanged and never retained.
 * @param operation Valid elementary operation selector; unsupported enclosure families decline.
 * @param precision Valid significant budget for both final coordinates.
 * @param[out] result Required two-slot fresh destination, changed only on successful rounding.
 * @return One for certified components, zero outside the enclosed domain, or minus one with
 * EINVAL/ENOMEM/EOVERFLOW/ERANGE. Release successful components with numf_free(). They follow
 * the caller's active temporary workspace, if any: escape them or capture a persistent parent
 * before that workspace ends. No source/default mutation, retained scratch or host-mode change
 * occurs. Independent immutable calls are reentrant; this entry never accepts agreement alone.
 */
int numc_elementary_enclosed_parts(const numc_t *value, unsigned operation, size_t precision, numf_t **result);

/**
 * @brief Attempt an enclosed principal Cartesian power, retaining exact unit-axis directions.
 * @param base Borrowed live Cartesian base, unchanged and never retained.
 * @param exponent Borrowed live Cartesian exponent, unchanged and never retained.
 * @param precision Valid significant budget for each result coordinate.
 * @param[out] result Required fresh destination, changed only on success; release with numc_free().
 * @return One on success, zero outside the bounded enclosed domain or on ambiguous rounding,
 * or minus one with EINVAL/ENOMEM/EOVERFLOW/ERANGE. Other exact, named, axial and large
 * inputs retain the caller's general power path. Ordinary inputs use certified logarithm/exponential
 * stages and a propagated component error bound. Exact quarter-turn powers of unit-axis bases
 * retain signed zero structurally and refine only their non-zero radial factor. Independent immutable calls
 * are reentrant; no source storage, temporary scratch or numerical default is retained or changed.
 */
int numc_power_bounded(const numc_t *base, const numc_t *exponent, size_t precision, numc_t **result);

/**
 * @brief Inspect the independent component presentation of a complex owner.
 * @param value Borrowed valid owner, unchanged and never retained.
 * @param imaginary True selects the imaginary component; false selects the real component.
 * @return Exact or floating for the selected live component. No allocation, ownership transfer,
 * precision/default/errno change or failure occurs. Independent read-only calls are reentrant.
 */
num_display_t numc_component_display(const numc_t *value, bool imaginary);

/**
 * @brief Compare the presentation categories of a complex owner's two embedded components.
 * @param value Borrowed valid owner, unchanged and never retained.
 * @return The common category, or mixed when the components differ. Allocates nothing, preserves
 * errno/defaults and transfers no ownership; independent read-only calls are reentrant.
 */
num_display_t numc_display_kind(const numc_t *value);

/**
 * @brief Clone two real-only values into one independent complex owner.
 * @param real Borrowed valid real component, unchanged and never retained.
 * @param imaginary Borrowed valid imaginary component, unchanged and never retained; may equal real.
 * @return Independent owner released with numc_free(), or NULL with EINVAL/ENOMEM/EOVERFLOW.
 * Components retain independent storage kinds and precision and outlive all source temporary scopes.
 * No source storage is shared; independent immutable calls are reentrant.
 */
numc_t *numc_create(const numr_t *real, const numr_t *imaginary);

/**
 * @brief Transfer two uniquely owned real values after allocating one complex control object.
 * @param real Required owning real handle address, cleared only on success.
 * @param imaginary Required distinct owning imaginary handle address, cleared only on success.
 * @return Owner released with numc_free(), or NULL with EINVAL/ENOMEM, preserving both inputs on failure.
 * The two handles must not be shallow aliases of one heap owner. No component allocation is added;
 * independently owned transfers are reentrant.
 */
numc_t *numc_take(numr_t *real, numr_t *imaginary);

/**
 * @brief Transfer completed real components with an already established finite working precision.
 * @param[in,out] real Required live owned component, cleared only after a complete successful transfer.
 * @param[in,out] imaginary Required distinct owned component with the same transfer policy.
 * @param precision Valid working budget already applied to every floating component by the caller.
 * @return Independent numc_free() owner, or NULL with EINVAL/ENOMEM and both components unchanged.
 * A floating component makes the known budget stable metadata; two exact components retain zero
 * stored precision and their usual default policy. No numerical rounding, component copying, named
 * regeneration or default/host-mode change occurs. Do not use this transfer for unrounded input
 * components with different budgets. Independent calls are reentrant.
 */
numc_t *numc_take_work(numr_t *real, numr_t *imaginary, size_t precision);

/**
 * @brief Round an ordinary floating Cartesian pair without manufacturing component owners.
 * @param value Borrowed valid complex owner, unchanged and never retained.
 * @param operation Valid index: zero for floor, one for ceiling, two for nearest halves away.
 * @param[out] answer Required fresh destination, assigned a numc_free() owner only on acceptance.
 * @return One on success, zero when either component requires exact/named dispatch, or minus one with
 * ENOMEM/EOVERFLOW on failure. Decline leaves answer unchanged. Components preserve separate precision,
 * signed zeros and classified limits. No source, default or host mode changes; immutable calls are reentrant.
 */
int numc_integral_capture(const numc_t *value, unsigned operation, numc_t **answer);

/**
 * @brief Round two ordinary floating coordinates at decimal boundaries without exported component owners.
 * @param value Borrowed valid Cartesian owner, unchanged and never retained.
 * @param parameter Signed decimal places, or a positive significant-digit count when significant is true.
 * @param significant Select significant-digit rather than fixed-place rounding.
 * @param inherited Whole-value exact/floating preference, or inherit to use each source component's
 * own preference. Only significant rounding of zero or non-finite coordinates inherits this policy.
 * @param[out] answer Required fresh output, assigned one independent numc_free() owner on success.
 * @return One on acceptance, zero for exact/named components or a bounded ambiguous decimal boundary,
 * or minus one with ENOMEM/EOVERFLOW/ERANGE after failure. Decline leaves the output unchanged. Each
 * coordinate retains its own precision, zero sign and non-finite classification. No source, default or
 * host mode changes; independently owned calls are reentrant and no temporary component escapes.
 */
int numc_decimal_capture(const numc_t *value, int64_t parameter, bool significant,
                         num_display_t inherited, numc_t **answer);

/**
 * @brief Scale independent Cartesian coordinates by a decimal power without temporary public scopes.
 * @param value Borrowed valid Cartesian owner, unchanged and never retained.
 * @param exponent Signed decimal exponent; INT_MIN is admitted for floating coordinates.
 * @return Independent numc_free() owner, or NULL with EINVAL/ENOMEM/EOVERFLOW/ERANGE. Exact coordinates
 * retain complete exact results and named coordinates regenerate. Non-zero floating coordinates use
 * the collective source budget; floating zeros retain their own budgets and signs, while infinities and NaNs keep their
 * classes. Exponent zero clones both original components. Ordinary floating pairs share one persistent
 * parent; numerical scratch expires before return and no borrowed source address escapes. Defaults and
 * host mode stay unchanged, caller scopes retain their normal policy, and immutable calls are reentrant.
 */
numc_t *numc_scale_decimal(const numc_t *value, int exponent);

/**
 * @brief Capture two materialised floating operands and their independent real handles in one allocation.
 * @param real Borrowed ordinary real operand, unchanged and never retained; immortal descriptors are invalid.
 * @param imaginary Borrowed ordinary imaginary operand, unchanged and never retained; may equal real.
 * @return Independent complex owner released with numc_free(), or NULL with EINVAL/ENOMEM/EOVERFLOW.
 * Both embedded components outlive their sources, retain separate precisions and do not reference an
 * automatic workspace. Clone a component before transferring it outside its parent. Concurrent captures
 * from immutable sources are reentrant; finite digits, zeros and non-finite classes survive, and no
 * partial result escapes on allocation failure.
 */
numc_t *numc_capture_floats(const numf_t *real, const numf_t *imaginary);

/**
 * @brief Capture rounded components or discrete mathematical limits in one independently owned result.
 * @param real Borrowed materialised real snapshot at precision, or NULL to use literals[0].
 * @param imaginary Borrowed materialised imaginary snapshot at precision, or NULL to use literals[1].
 * @param literals Required two-element recipe array, ignored for each non-NULL snapshot.
 * @param precision Supported binary budget retained by both components; sources must already match it.
 * @return Independent complex owner released with numc_free(), or NULL with EINVAL/ENOMEM/EOVERFLOW.
 * Recipes admit finite zero/one/two, signed infinity and quiet NaN. Immortal source descriptors are invalid;
 * materialise them first. Neither source storage nor recipes are retained. Embedded components outlive
 * the sources, but must be cloned before transfer outside this parent. Immutable captures are reentrant.
 */
numc_t *numc_capture_result(const numf_t *real, const numf_t *imaginary,
                            const numf_literal_t *literals, size_t precision);

/**
 * @brief Construct an owned Cartesian pair from two previously validated discrete mathematical limits.
 * @param literals Required pair of finite zero/unit/two, signed infinity or quiet NaN semantic recipes.
 * @param precision Supported binary budget established by the original live operands.
 * @return Independent numc_free() owner, or NULL with ENOMEM/EOVERFLOW. Callers establish the recipe
 * and precision preconditions. Components live in the parent allocation; clone before exporting them.
 * No recipe is retained and no source, default, errno-on-success or host-mode changes occur. Independent
 * constructions are reentrant.
 */
numc_t *numc_literal_pair(const numf_literal_t *literals, size_t precision);

/**
 * @brief Deep-clone one complex value, preserving each component's exactness and precision.
 * @param value Borrowed valid complex owner, unchanged and never retained; NULL is invalid.
 * @return Independent owner released with numc_free(), or NULL with EINVAL/ENOMEM/EOVERFLOW.
 * No component storage is shared, and independent immutable calls are reentrant.
 */
numc_t *numc_clone(const numc_t *value);

/**
 * @brief Release both owned real components and the complex control object.
 * @param value Owned complex or NULL; double release is invalid.
 * @return Nothing. Every borrowed component/view expires. Independently owned values may be freed concurrently.
 */
void numc_free(numc_t *value);

/**
 * @brief Borrow one read-only real-only component without copying its storage.
 * @param value Borrowed live complex owner, unchanged and never retained.
 * @param component Valid component index.
 * @return Borrowed immutable numr pointer, or NULL with EINVAL. Never mutate/destroy this pointer or
 * retain it after the complex owner is released. No allocation occurs; immutable reads are reentrant.
 */
const numr_t *numc_component(const numc_t *value, numc_component_t component);

/**
 * @brief Query an explicitly assigned complex working budget, or derive it from the real components.
 * @param value Borrowed live complex value or NULL, unchanged and never retained.
 * @return Explicit assigned precision when present, otherwise the maximum component precision; NULL and
 * unassigned all-exact pairs give zero. Shared named components follow the current default policy.
 * Exact component values are retained when a working budget is assigned. No numerical rounding or allocation occurs;
 * immutable independent calls are reentrant.
 */
size_t numc_precision(const numc_t *value);

/**
 * @brief Borrow an ordinary non-finite real source lying on a signed-zero imaginary axis.
 * @param value Borrowed complex owner or NULL, unchanged and never retained.
 * @param[out] literal Required real classification/sign destination, changed only on success.
 * @param[out] imaginary_negative Required destination for the imaginary zero's sign, changed only on success.
 * @return Borrowed NaN/infinity real component, or NULL for other sources, preserving the destination.
 * The view expires with its parent. No source digits, precision default, errno or host mode changes occur;
 * no cache is generated and immutable independent queries are reentrant.
 */
const numf_t *numc_nonfinite_axis(const numc_t *value, numf_literal_t *literal, bool *imaginary_negative);

/**
 * @brief Query whether both components retain exact integer or fractional storage.
 * @param value Borrowed owner or NULL, unchanged and never retained.
 * @return True for two exact components, false otherwise; allocates nothing and is reentrant.
 */
bool numc_is_exact(const numc_t *value);

/**
 * @brief Query whether the imaginary component is numerical zero, including floating signed zero.
 * @param value Borrowed owner or NULL, unchanged and never retained.
 * @return True for a real numerical value, false for NULL or a non-zero imaginary component; allocates nothing.
 */
bool numc_is_real(const numc_t *value);

/**
 * @brief Clone with a new precision for each floating component, leaving exact components exact.
 * @param value Borrowed live owner, unchanged and never retained.
 * @param precision Valid non-zero significant binary precision.
 * @return Independent owner released with numc_free(), or NULL with EINVAL/ENOMEM/EOVERFLOW.
 * No partial replacement escapes on failure. Increasing precision does not reconstruct discarded digits.
 */
numc_t *numc_with_precision(const numc_t *value, size_t precision);

/**
 * @brief Capture both original components as floating owners at an explicit significant precision.
 * @param value Borrowed live Cartesian owner, unchanged and never retained.
 * @param precision Valid non-zero significant bits, applied independently to both coordinates.
 * @return Independent numc_free() owner, or NULL with EINVAL/ENOMEM/EOVERFLOW, preserving the source.
 * Exact coordinates convert to floating storage, unlike numc_with_precision(); ordinary digits round
 * once and named coordinates regenerate at the requested budget. Signed zeros and classified values
 * survive. The final parent owns both captured components independently of any temporary workspace.
 * No source, default or host-mode change occurs; immutable independent calls are reentrant.
 */
numc_t *numc_float_copy(const numc_t *value, size_t precision);

/**
 * @brief Negate both real-only components without coercing exact values to floating storage.
 * @param value Borrowed live owner, unchanged and never retained.
 * @return Independent owner released with numc_free(), or NULL with EINVAL/ENOMEM/EOVERFLOW.
 * Floating zero signs reverse. No component storage is shared and calls are reentrant.
 */
numc_t *numc_neg(const numc_t *value);

/**
 * @brief Consume a uniquely owned complex value and negate both real components.
 * @param value Unique ordinary owner or NULL, consumed even if component replacement fails.
 * @return Negated owner released with numc_free(), or NULL with EINVAL/ENOMEM/EOVERFLOW.
 * Ordinary finite components reverse sign in place. Exact or named components retain their own policies.
 * Shared imaginary-unit descriptors are cloned rather than changed or freed. Callers detach a published
 * numerical scope root before transfer and republish the returned owner. Independent owners are reentrant.
 */
numc_t *numc_negate_owned(numc_t *value);

/**
 * @brief Form the complex conjugate by negating only the imaginary component.
 * @param value Borrowed live owner, unchanged and never retained.
 * @return Independent owner released with numc_free(), or NULL with EINVAL/ENOMEM/EOVERFLOW.
 * Real storage and both precision policies survive; imaginary floating zero changes sign. Calls are reentrant.
 */
numc_t *numc_conjugate(const numc_t *value);

/**
 * @brief Compute the principal square root of a real radicand, promoting negative inputs to a complex result.
 * @param value Borrowed real-only value, unchanged and never retained.
 * @param precision Valid significant binary precision for non-exact or floating roots.
 * @return Independent complex owner released with numc_free(), or NULL with EINVAL/ENOMEM/EOVERFLOW.
 * Negative non-zero inputs produce zero real part and a positive imaginary root; non-negative inputs
 * produce the real root and zero imaginary part. Exact roots remain exact; floating signed zero is retained.
 * This entry accepts real radicands; the general complex-radicand algorithm is a separate operation.
 */
numc_t *numc_sqrt_real(const numr_t *value, size_t precision);

/**
 * @brief Combine two complex values through independent real-component dispatch.
 * @param left Borrowed live complex value, unchanged and never retained.
 * @param right Borrowed live complex value; may equal left.
 * @param operation Valid real arithmetic column, interpreted as a complex operation.
 * @param precision Significant binary budget for floating component results.
 * @return Independent owner released with numc_free(), or NULL on invalid input, allocation or range failure.
 * Complex zero divisors produce infinity/NaN components according to the scalar signs. Defined exact
 * components remain exact; no partial result escapes and independent calls are reentrant.
 */
numc_t *numc_binary(const numc_t *left, const numc_t *right, numr_operation_t operation, size_t precision);

/**
 * @brief Attempt a directly embedded sum of two ordinary finite Cartesian pairs.
 * @param sources Validated borrowed views ordered left real/imaginary, then right real/imaginary.
 * @param subtract Subtract the right pair when true; otherwise add it.
 * @param precision Valid independent nearest-even significant-bit budget for both coordinates.
 * @param[out] result Required fresh destination, unchanged unless the complete result is accepted.
 * @return One with an independent numc_free() owner, zero for an exact alignment exceeding the bounded
 * scratch span, or minus one with ENOMEM/EOVERFLOW. No source or scratch address escapes; signed zeros,
 * caller precision and host mode are preserved. Immutable independent calls are reentrant.
 */
int numc_sum_float_views(const numf_view_t *sources, bool subtract, size_t precision, numc_t **result);

/**
 * @brief Borrow four ordinary finite coordinates from a complex operand pair.
 * @param left Borrowed live complex owner, unchanged and never retained.
 * @param right Borrowed live complex owner, unchanged; may equal left.
 * @param[out] views Required four-view span, ordered left real/imaginary then right real/imaginary.
 * @return True when all coordinates are ordinary finite floats; false otherwise, with the destination
 * span unspecified. Accepted words expire with their original owners. No allocation, ownership transfer,
 * errno, default or host-mode change occurs. Independent immutable calls are reentrant.
 */
bool numc_borrow_binary_views(const numc_t *left, const numc_t *right, numf_view_t *views);

/**
 * @brief Attempt ordinary floating Cartesian multiplication followed by separately rounded accumulation.
 * @param accumulator Borrowed live complex owner, unchanged and never retained.
 * @param left Borrowed live complex multiplier, unchanged; may equal either other input.
 * @param right Borrowed live complex multiplier, unchanged.
 * @param subtract Subtract the rounded product when true; otherwise add it.
 * @param[out] result Required fresh slot, changed only when handled; release its independent owner with numc_free().
 * @return One on success, zero for exact/named/non-finite coordinates with result unchanged, or minus one with
 * NULL output on allocation/range failure. The product uses the wider multiplier precision, and the final
 * sum uses the wider product/accumulator precision. No single-rounding replacement is made. Scratch never
 * escapes, inputs and defaults are preserved, and immutable independent calls are reentrant.
 */
int numc_accumulate_floats(const numc_t *accumulator, const numc_t *left, const numc_t *right,
                             bool subtract, numc_t **result);

/**
 * @brief Attempt a positive integer power of ordinary finite Cartesian coordinates with certified rounding.
 * @param value Borrowed live complex owner, unchanged and never retained.
 * @param exponent Positive integer order; this bounded path admits orders two through sixty-four.
 * @param precision Valid final significant binary bits, applied independently to both components.
 * @param[out] result Required fresh destination changed only on acceptance; release its owner with numc_free().
 * @return One when both absolute-error enclosures round identically, zero for exact/named/special
 * components, axes, ambiguous zeros or work exceeding 65504 bits, or minus one with
 * EINVAL/ENOMEM/EOVERFLOW on failure. Decline preserves result. Original source digits determine
 * every retry; no approximate component is snapped to zero. Scratch never escapes and the returned
 * parent owns its components independently. Defaults and host mode are unchanged; immutable calls are reentrant.
 */
int numc_integer_power_bounded(const numc_t *value, unsigned long exponent, size_t precision, numc_t **result);

/**
 * @brief Combine a real scalar with a complex value using scalar-aware arithmetic.
 * @param value Borrowed live complex owner, unchanged and never retained.
 * @param scalar Borrowed live real scalar, unchanged and never retained.
 * @param operation Valid NUMR_ADD/SUBTRACT/MULTIPLY/DIVIDE column; other values fail with EINVAL.
 * @param scalar_left True for scalar op value, false for value op scalar.
 * @param precision Valid significant binary budget for floating result components.
 * @return Independent owner released with numc_free(), or NULL with EINVAL/ENOMEM/EOVERFLOW.
 * Sums copy the imaginary component, negating it only for scalar minus complex; its signed zero retains
 * the complex continuation's cut side. Products and complex/scalar quotients operate on two independent
 * real components. Scalar/complex division uses the complete complex denominator. Exact components remain
 * exact; failure releases partial results and leaves both inputs unchanged. Independent calls are reentrant.
 */
numc_t *numc_real_binary(const numc_t *value, const numr_t *scalar, numr_operation_t operation,
                         bool scalar_left, size_t precision);

/**
 * @brief Expand an entire Gaussian cumulative integral around its original real coordinate.
 * @param real Borrowed finite real coordinate captured at least32 bits wider than working.
 * @param imaginary Borrowed non-zero finite imaginary coordinate, with the same capture policy.
 * @param transformed_real Borrowed -real/sqrt(2), captured with at most one relative working ulp.
 * @param root_half Borrowed growing1/sqrt(2) value at least32 bits wider than working.
 * @param working Valid significant work budget; unsupported regions are declined unchanged.
 * @param target Valid final component precision below working.
 * @param[out] result Required two-slot fresh destination assigned independent numf_free() work owners on success.
 * @param[out] errors Required two-slot fresh destination receiving absolute component-radius exponents.
 * @return One for enclosed twice-Phi(real+i*imaginary) work, zero outside the admitted region, minus one
 * with EINVAL/ENOMEM/EOVERFLOW/ERANGE. A Cauchy bound decides truncation; separate component radii
 * retain tiny transverse coordinates. No final public result, source/default mutation, host-mode change
 * or retained scratch occurs. The caller owns final rounding and workspace escape; immutable calls are reentrant.
 */
int numc_normal_axis_work(const numf_t *real, const numf_t *imaginary,
                                      const numf_t *transformed_real, const numf_t *root_half,
                                      size_t working, size_t target, numf_t **result, __int128 *errors);
