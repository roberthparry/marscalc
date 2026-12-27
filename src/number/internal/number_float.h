/**
 * @file number_float.h
 * @brief Declaration-only precision, classification and floating construction for the private numf backend.
 *
 * Number's value facade, the numf implementation and its differential tests share this interface.
 * Concrete storage remains private. A view borrows immutable significand words until its owner is freed;
 * the represented finite value is (-1)^negative * significand * 2^scale. NaN and infinity have explicit
 * classifications and never expose a finite significand view. Public callers use number-t.h.
 *
 * This interface is private to Number and its own verification clients. Other modules use
 * number-t.h or the controlled Number facades in src/internal/.
 *
 */
#pragma once
#if !defined(MARS_NUMBER_FLOAT_INTERNAL_ACCESS) && \
    (!defined(__INTELLISENSE__) || !defined(__INCLUDE_LEVEL__) || __INCLUDE_LEVEL__ > 0)
#error "Define MARS_NUMBER_FLOAT_INTERNAL_ACCESS immediately before this header"
#endif

#include "qfloat-t.h"
#include "number-t.h"

/** @brief Private floating owner, including quiet NaN and signed infinities; released with numf_free(). */
typedef struct _numf_t numf_t;

/** @brief Independent numerical classification flags; finite storage sets neither special flag. */
typedef enum _numf_class_t {
    NUMF_CLASS_FINITE = 0, /**< Ordinary finite storage or a regenerating finite constant. */
    NUMF_CLASS_INFINITY = 1, /**< Signed infinity. */
    NUMF_CLASS_NAN = 2, /**< Quiet not-a-number. */
    NUMF_CLASS_INVALID = 4 /**< No live floating owner. */
} numf_class_t;

/**
 * @brief Semantic zero, unit, two, NaN or infinity recipe, independent of floating-owner representation.
 * Finite recipes contain only magnitude zero, one or two. The mathematical limit layer supplies validated
 * recipes; constructors capture their value and selected precision without retaining this description.
 */
typedef struct _numf_literal_t {
    uint64_t magnitude; /**< Zero, one or two for a finite recipe; ignored for NaN and infinity. */
    numf_class_t classification; /**< Finite, infinity or NaN; invalid is never a value recipe. */
    bool negative; /**< Sign of zero, one or infinity; quiet NaN ignores the sign. */
} numf_literal_t;

/**
 * @brief Inspect classification without materialising named finite constants.
 * @param value Borrowed owner or NULL, unchanged and never retained.
 * @return Classification, or NUMF_CLASS_INVALID for NULL. No allocation, errno, precision-default
 * or host-environment changes occur; immutable values are reentrant.
 */
numf_class_t numf_classification(const numf_t *value);

/** @brief Direct-index ordinary endpoints shared by the native mathematical limit families. */
typedef enum _numf_endpoint_t {
    NUMF_ENDPOINT_ZERO, /**< Either ordinary floating zero; its sign remains on the source. */
    NUMF_ENDPOINT_NEG_ONE, /**< Ordinary negative unit. */
    NUMF_ENDPOINT_ONE, /**< Ordinary positive unit. */
    NUMF_ENDPOINT_TWO, /**< Ordinary positive two. */
    NUMF_ENDPOINT_NEG_INF, /**< Negative infinity, including its shared descriptor. */
    NUMF_ENDPOINT_INF, /**< Positive infinity, including its shared descriptor. */
    NUMF_ENDPOINT_NAN, /**< Quiet NaN, including its shared descriptor. */
    NUMF_ENDPOINT_COUNT /**< Exclusive direct-index bound; also denotes an unrecognised source. */
} numf_endpoint_t;

/**
 * @brief Classify a discrete mathematical endpoint without constructing an intermediate view.
 * @param value Borrowed live floating owner, unchanged and never retained; NULL declines.
 * @return Direct-index endpoint identity or NUMF_ENDPOINT_COUNT for another value or NULL.
 * Named finite identities decline even when a short snapshot resembles an endpoint. No allocation,
 * cache generation, errno, precision-default or host-mode change occurs. An ordinary signed zero's
 * sign is deliberately retained only on its source. Independent immutable calls are reentrant.
 */
numf_endpoint_t numf_endpoint_kind(const numf_t *value);

/**
 * @brief Read a discrete endpoint and its source precision through one native metadata inspection.
 * @param value Borrowed live floating owner, unchanged and never retained; NULL declines.
 * @param[out] precision Optional output receiving effective source bits for every valid value,
 * including an unrecognised finite endpoint. NULL source leaves this output unchanged.
 * @return Direct-index endpoint identity, or NUMF_ENDPOINT_COUNT for another value or NULL. Owned
 * snapshots retain stored precision; permanent named aliases read the calling default. Finite named
 * identities decline without generating digits. No allocation, retained address, errno, default or
 * host-mode change occurs. Independent immutable calls and disjoint outputs permit reentrant use.
 */
numf_endpoint_t numf_endpoint_info(const numf_t *value, size_t *precision);

/**
 * @brief Construct a quiet NaN or signed infinity with an explicit precision policy.
 * @param classification NUMF_CLASS_NAN or NUMF_CLASS_INFINITY; other values are invalid.
 * @param negative Infinity's sign; ignored for canonical quiet NaN.
 * @param precision Supported non-zero binary budget, retained without finite digits.
 * @return Independent numf_free() owner, or NULL with EINVAL/ENOMEM/EOVERFLOW.
 * Workspace temporaries require numf_escape() before retention. No input, default or host-mode
 * changes occur; independent workspaces and persistent destinations are reentrant.
 */
numf_t *numf_special(numf_class_t classification, bool negative, size_t precision);

/**
 * @brief Inspect numerical sign without confusing NaN with finite zero.
 * @param value Borrowed owner or NULL, unchanged and never retained.
 * @return Minus one or one for non-zero real values including infinities; zero for signed zero,
 * NaN or NULL. Named finite constants may grow their immutable cache and retain failure errno.
 * Defaults and the host rounding mode remain unchanged; immutable calls are reentrant.
 */
int numf_sign(const numf_t *value);

/**
 * @brief Read the sign bit of finite values, signed zero and infinity.
 * @param value Borrowed owner or NULL, unchanged and never retained.
 * @return Stored sign, or false for NULL or canonical NaN. Named finite values may materialise a
 * cache generation, retaining errno on failure. Defaults and host mode remain unchanged.
 */
bool numf_signbit(const numf_t *value);

/**
 * @brief Recognise signed finite zero without treating a special value as zero.
 * @param value Borrowed owner or NULL, unchanged and never retained.
 * @return True only for finite zero. No allocation, errno, default or environment changes occur;
 * independently owned and immutable shared values are reentrant.
 */
bool numf_is_zero(const numf_t *value);

/** @brief Immutable exact dyadic view of a stored, already rounded floating-point value. */
typedef struct _numf_view_t {
    const uint64_t *words; /**< Borrowed positive significant words; NULL permitted for zero count. */
    size_t count; /**< Significant word count; zero represents signed zero. */
    size_t precision; /**< Requested binary precision, including bits currently zero. */
    int64_t scale; /**< Exact binary exponent applied to the unsigned integer significand. */
    bool negative; /**< Sign bit, retained even for zero. */
    bool qfloat; /**< True when the owner carries an exact binary64 cache for native/qfloat operation selection. */
} numf_view_t;

/**
 * @brief Approximate a validated dyadic view for a numerical trial point, retaining two leading words.
 * @param source Required borrowed canonical view, unchanged and never retained; zero permits NULL words.
 * @return Signed binary64 estimate, signed zero below the trial scale range, or signed infinity above it.
 * Scales outside [-1200,1000] clamp before conversion. Host rounding affects the estimate; ldexp may
 * report overflow/underflow through errno within that range. The host mode itself is unchanged.
 * This allocation-free helper does not certify result digits or promise correctly rounded conversion;
 * callers must verify trials independently. Immutable disjoint calls are reentrant.
 */
double numf_trial_value(const numf_view_t *source);

/**
 * @brief Check that precision and scratch-size arithmetic are representable before construction.
 * @param bits Requested significant binary bits, passed by value.
 * @return true for a supported non-zero precision; false otherwise. Allocates nothing and is reentrant.
 * This validates address/exponent arithmetic, not available physical memory; allocation may still fail.
 */
bool num_precision_valid(size_t bits);

/**
 * @brief Read the significant-bit policy retained by a finite owner.
 * @param value Borrowed immutable owner, unchanged and never retained; NULL is permitted.
 * @return Stored binary precision, or zero for NULL. No allocation occurs; concurrent immutable reads are safe.
 */
size_t numf_precision(const numf_t *value);

/**
 * @brief Read the maximum precision of two floating components without repeating scalar policy dispatch.
 * @param real Borrowed immutable floating component, or NULL for an exact component.
 * @param imaginary Borrowed immutable floating component, or NULL for an exact component.
 * @return Maximum retained precision, or zero for two NULL inputs. Immortal descriptors follow the
 * current default. No owner, source, errno or host mode changes occur; immutable queries are reentrant.
 */
size_t numf_pair_precision(const numf_t *real, const numf_t *imaginary);

/**
 * @brief Inspect a non-finite real source and an already identified floating or exact-zero imaginary component.
 * @param real Borrowed live floating real component, unchanged and never retained.
 * @param imaginary Borrowed floating imaginary component, or NULL for a separately proved exact zero.
 * @param[out] literal Required destination for the real component's classification and sign, changed only on success.
 * @param[out] imaginary_negative Required destination for the imaginary zero's sign, changed only on success.
 * @return The borrowed real source for NaN/infinity on a zero imaginary axis, or NULL otherwise. Views
 * expire with their owners. No materialisation, numerical allocation, errno or environment change occurs;
 * immutable queries with disjoint output slots are reentrant.
 */
const numf_t *numf_nonfinite_axis(const numf_t *real, const numf_t *imaginary,
                                  numf_literal_t *literal, bool *imaginary_negative);

/**
 * @brief Read the canonical odd significand's stored significant-bit count without constructing a view.
 * @param value Borrowed finite owner or NULL, unchanged and never retained.
 * @return Actual significant bits, or zero for zero, NULL or failed named materialisation. EOVERFLOW
 * reports a count outside size_t. Ordinary owners allocate nothing; named descriptors follow their
 * current precision and may grow an immutable cache. Defaults and host mode remain unchanged, and
 * independent immutable calls are reentrant.
 */
size_t numf_significand_bits(const numf_t *value);

/**
 * @brief Read a non-zero canonical significand fitting one native word without constructing a view.
 * @param value Borrowed finite owner or NULL, unchanged and never retained.
 * @param[out] mantissa Required destination, written only on success; numerical sign remains separate.
 * @return True for a non-zero one-word significand, false preserving mantissa for zero, wider storage,
 * NULL arguments or failed named materialisation. Named generation retains errno on failure. Ordinary
 * owners allocate nothing; lazy named caches may grow. Defaults and host mode remain unchanged and
 * independent immutable calls are reentrant. Borrowed numerical storage never escapes.
 */
bool numf_significand_u64(const numf_t *value, uint64_t *mantissa);

/**
 * @brief Convert native floating storage to IEEE binary64 with nearest-even normal/subnormal rounding.
 * @param value Borrowed floating owner or NULL, unchanged and never retained. NaN and infinities survive.
 * @return Rounded binary64, signed infinity on overflow, signed zero on underflow, or NaN with EINVAL
 * for NULL and the existing errno after failed named materialisation. Ordinary values allocate nothing;
 * exact native caches are reused and other significands retain their guard/sticky information until
 * final integer encoding. Named descriptors follow their current growing precision policy. No source,
 * precision default or host rounding mode changes; immutable calls are reentrant.
 */
double numf_to_double(const numf_t *value);

/**
 * @brief Encode one validated canonical unsigned word times a binary scale as nearest-even binary64.
 * @param magnitude Odd positive word, or zero, passed by value.
 * @param scale Exact binary scale applied to the word, passed by value.
 * @param negative Result sign, including zero.
 * @return Rounded binary64, with signed overflow infinity/underflow zero. No allocation, errno or host-mode
 * change occurs; callers establish the canonical-word precondition. Independent calls are reentrant.
 */
double numf_word_to_double(uint64_t magnitude, int64_t scale, bool negative);

/**
 * @brief Decode a validated finite binary64 into a canonical unsigned word and separate scale/sign.
 * @param number Finite binary64 input, excluding infinities and NaNs.
 * @param[out] scale Required output for the exact binary exponent of the returned word.
 * @param[out] negative Required distinct output for the sign, retained for zero.
 * @return Odd positive significant word, or zero for either signed zero, with scale-1074 for zero.
 * Nothing is allocated or retained, errno and the host environment remain unchanged, and disjoint
 * outputs permit reentrant calls. This controlled decoder shares native interchange with the owning module.
 */
uint64_t numf_double_parts(double number, int64_t *scale, bool *negative);

/**
 * @brief Split a complete dyadic into a supplied rounded leading double and its exact-residual low double.
 * @param source Borrowed normalised dyadic view, possibly with an even significand; zero permits NULL words.
 * @param high Correct nearest-even binary64 rounding of the complete source, including its zero sign.
 * @return Pair with high unchanged and a nearest-even low component from the exact source-high residual.
 * Leading infinity has a positive zero low component. Exact residual zero has positive low zero. No owner,
 * source digit or address escapes, no allocation or environment/default change occurs, and immutable calls
 * are reentrant. Callers establish valid views and the supplied high-rounding precondition.
 */
qfloat_t numf_view_to_qfloat(const numf_view_t *source, double high);

/**
 * @brief Convert original finite storage to a leading double and independently rounded exact residual.
 * @param value Borrowed finite owner or NULL, unchanged and never retained.
 * @return Native qfloat pair, signed infinity after leading overflow, or QF_NAN with EINVAL for NULL
 * and the existing errno after failed named generation. Ordinary owners allocate nothing and exact caches
 * return a zero low component; shared named identities generate at least128 significant work bits and
 * explicit snapshots retain their stored digits. Named caches retain their growing precision policy. Source precision,
 * defaults and host mode remain unchanged; immutable calls are reentrant.
 */
qfloat_t numf_to_qfloat(const numf_t *value);

/**
 * @brief Round an immutable integer magnitude times a power of two to nearest, with ties to even.
 * @param words Borrowed least-significant-first words, unchanged and never retained; NULL allowed for zero count.
 * @param count Readable input count; leading zero words are accepted.
 * @param scale Binary exponent applied before rounding; exponent overflow is rejected.
 * @param negative Requested sign, retained for zero.
 * @param precision Significant binary bits, at least one.
 * @return Independent finite owner released with numf_free(), or NULL with EINVAL/ENOMEM/EOVERFLOW.
 * The rounded significand is canonical and odd unless zero. Eligible binary64 operands carry a native cache
 * for native double and certified qfloat arithmetic; longer significands retain words without an encoding round trip.
 * Greater precision or an unsafe component exponent always retains the full requested precision and range.
 * Private owners are manually released; independent calls are reentrant.
 */
numf_t *numf_from_words(const uint64_t *words, size_t count, int64_t scale, bool negative, size_t precision);

/**
 * @brief Restore a complete captured dyadic without rounding away digits beyond its working precision.
 * @param words Borrowed least-significant-first magnitude, unchanged; NULL is permitted only for zero count.
 * @param count Readable word count; leading zero words are discarded.
 * @param scale Exact binary scale, subject to the ordinary finite exponent bounds.
 * @param negative Numerical sign, retained for zero as well as non-zero magnitudes.
 * @param precision Positive working precision retained independently of the captured significand length.
 * @return Independent numf_free() owner, or NULL with EINVAL/ENOMEM/EOVERFLOW on invalid input or failure.
 * Intended for lossless native-value records. Callers bound the input size before restoring it. No source
 * address is retained and no numerical defaults or host modes change; independent calls are reentrant.
 */
numf_t *numf_capture_words(const uint64_t *words, size_t count, int64_t scale, bool negative, size_t precision);

/**
 * @brief Round a finite magnitude, resolving an exact halfway case with a proved infinitesimal tail.
 * @param words Borrowed least-significant-first magnitude, unchanged; NULL allowed only for zero count.
 * @param count Readable magnitude length, with leading zero words permitted.
 * @param scale Exact binary exponent applied to the magnitude.
 * @param negative Result sign, retained even for zero.
 * @param precision Valid significant binary precision.
 * @param tail Zero for ordinary ties to even; +1/-1 resolves a tie above/below the unsigned magnitude.
 * Caller proves a non-zero tail is smaller than every non-zero distance to a rounding boundary.
 * @return Independent owner released with numf_free(), or NULL with EINVAL/ENOMEM/EOVERFLOW.
 * Inputs remain unchanged and no scratch escapes; independent calls are reentrant.
 */
numf_t *numf_round_tail(const uint64_t *words, size_t count, int64_t scale, bool negative, size_t precision, int tail);

/**
 * @brief Round a same-sign exact dyadic magnitude enclosure, allocating only an accepted result.
 * @param lower Borrowed non-negative lower magnitude, readable for count words and never retained.
 * @param upper Borrowed upper magnitude, at least lower, with the same readable length and scale.
 * @param count Common readable length; leading zero words are allowed and zero permits NULL inputs.
 * @param scale Exact common binary scale; overflowing canonical result exponents are rejected.
 * @param negative Common result sign; magnitude order reverses numerical order for negative results.
 * @param precision Valid requested significant binary precision, with nearest-even rounding.
 * @param[out] result Required destination changed only on success; release its independent owner with numf_free().
 * @return One if both endpoints round identically, zero if they differ, or minus one with
 * EINVAL/ENOMEM/EOVERFLOW on failure. No midpoint guess or precision reduction is used. Exact source
 * prefixes and rounding plans are compared directly; only the accepted owner is allocated. Immutable
 * calls are reentrant and no source address escapes.
 */
int numf_round_interval_words(const uint64_t *lower, const uint64_t *upper, size_t count, int64_t scale,
                               bool negative, size_t precision, numf_t **result);

/**
 * @brief Round a finite approximation with a caller-proved relative binary error enclosure.
 * @param value Borrowed non-zero finite approximation, unchanged and never retained.
 * @param error_bits Radius exponent allowance: radius is 2^(top(value)-precision(value)+error_bits).
 * The caller must prove that this radius bounds the mathematical error; this function does not infer it.
 * @param precision Requested significant result bits, with nearest-even rounding.
 * @param[out] result Required destination changed only on acceptance; release its owner with numf_free().
 * @return One for equal rounded endpoints, zero for ambiguous/zero/too-short approximations, or minus
 * one with EINVAL/ENOMEM/EOVERFLOW on failure. A mantissa-distance proof first checks strict interior
 * intervals. Other cases construct exact dyadic endpoints without intermediate owners; wide scratch
 * is released before return. Immutable independent calls are reentrant and the source is unchanged.
 */
int numf_round_relative(const numf_t *value, unsigned error_bits, size_t precision, numf_t **result);

/**
 * @brief Round a quotient with a caller-proved relative uncertainty in its finite operands.
 * @param numerator Borrowed finite numerator, unchanged and never retained.
 * @param denominator Borrowed non-zero finite denominator, unchanged and never retained.
 * @param relative_error_bits The true mathematical quotient differs from the stored operands' exact
 * quotient by at most 2^-relative_error_bits times its magnitude. The caller must prove this bound.
 * @param precision Valid requested significant binary precision, with nearest-even rounding.
 * @param[out] result Required fresh destination changed only on acceptance; release with numf_free().
 * @return One if the entire propagated enclosure rounds identically, zero for unsupported or ambiguous
 * cases, or minus one with EINVAL/EDOM/ENOMEM/EOVERFLOW on failure. A declined result retains no owner;
 * callers may use their ordinary guarded computation. Independent immutable calls are reentrant.
 */
int numf_quotient_enclosed(const numf_t *numerator, const numf_t *denominator, size_t relative_error_bits,
                            size_t precision, numf_t **result);

/**
 * @brief Round a finite approximation using a caller-proved absolute binary error radius.
 * @param value Borrowed live stored finite approximation, unchanged and never retained.
 * @param error Signed exponent e of a proved absolute radius2^e, within the supported int64 scale range.
 * @param precision Valid requested significant result bits, independently of the approximation's storage precision.
 * @param[out] result Required fresh destination changed only on acceptance; release with numf_free().
 * @return One for certified nearest-even rounding, zero for zero/ambiguous/too-short work, minus one with
 * EINVAL/ENOMEM/EOVERFLOW on failure. Conversion uses the actual stored precision, never an external
 * requested work budget. Radii below one stored ulp are conservatively widened to that ulp. No source,
 * default or host-mode changes occur; separate immutable calls are reentrant and workspace owners
 * require the ordinary capture or escape before their region expires.
 */
int numf_round_absolute(const numf_t *value, __int128 error, size_t precision, numf_t **result);

/**
 * @brief Certify an absolute rounding enclosure and allocate an accepted result with persistent ownership.
 * @param value Borrowed finite approximation, unchanged; it may reside in the caller's temporary region.
 * @param error Caller-proved absolute radius exponent, representing an error at most2^error.
 * @param precision Valid requested significant binary precision, rounded to nearest with ties to even.
 * @param[out] result Required fresh destination, changed only on success; release its owner with numf_free().
 * @return One for identical rounded endpoints, zero for ambiguity, or minus one with
 * EINVAL/ENOMEM/EOVERFLOW on failure. The accepted owner remains valid after enclosing work expires.
 * Calling-thread temporary allocation is restored before returning on every path. The numerical
 * certificate, input/default/host-mode preservation and independent-call reentrancy match numf_round_absolute().
 */
int numf_round_absolute_persistent(const numf_t *value, __int128 error, size_t precision, numf_t **result);

/**
 * @brief Capture a qfloat pair exactly or with one requested final rounding.
 * @param input Borrowed-by-value qfloat pair; sparse finite component exponents are preserved exactly.
 * @param precision Valid non-zero significant binary precision, or zero to retain the complete native pair
 * with its established 106-bit working policy. Explicit precisions round the finite sum once.
 * @return Independent owner released with numf_free(), or NULL with EINVAL/ENOMEM/EOVERFLOW.
 * NaN propagates and opposite infinities produce NaN. Signed infinity/zero survives. No input storage
 * is retained; independent calls are reentrant.
 */
numf_t *numf_from_qfloat(qfloat_t input, size_t precision);

/**
 * @brief Resolve a signed-unit reciprocal of a catalogue constant using its exact identity.
 * @param left Borrowed live numerator, unchanged and never retained; only an ordinary unit is admitted.
 * @param right Borrowed live denominator, unchanged and never retained; only named reciprocal pairs are admitted.
 * @param precision Required positive result precision.
 * @param[out] result Fresh required slot, assigned an independent numf_free() owner only on recognition.
 * @return One on success, zero on decline with result unchanged, or minus one on allocation failure.
 * No rounded proximity establishes an identity. Defaults and host rounding are unchanged; immutable calls are reentrant.
 */
int numf_named_reciprocal(const numf_t *left, const numf_t *right, size_t precision, numf_t **result);

/**
 * @brief Capture an already proved nearest-even native result without recomputing its rounding.
 * @param value Finite binary64 point, already rounded to precision, borrowed by value.
 * @param precision Valid requested significant budget from1 through53, already validated by the caller.
 * @return Independent numf_free() owner, or NULL with ENOMEM. Finite input, valid precision and final
 * rounding are caller preconditions. The constructor retains exact zero signs and ordinary workspace
 * ownership; escaping callers retain the standard numf_escape()/publication policy. No source or default
 * mutation occurs, no external digits enter the result and immutable calls are reentrant.
 */
numf_t *numf_capture_native_rounded(double value, size_t precision);

/**
 * @brief Consume a uniquely owned finite value and change only its exact binary scale and sign.
 * @param value Unique owner to consume, an immutable inline view to copy, or NULL to propagate failure unchanged.
 * @param shift Exact signed binary exponent increment, ignored for numerical zero.
 * @param negate Reverse the sign, including signed zero, when true.
 * @return Updated owner released with numf_free(), or NULL with ENOMEM/EOVERFLOW, consuming an ordinary
 * input owner. Immutable inline views and shared descriptors remain unchanged on success or failure.
 * Ordinary owners retain their precision and digit allocation. Inline views and shared immortal descriptors are copied,
 * and transformed snapshots lose their original named identity. No borrowed alias may outlive mutation;
 * independent owners may be transformed concurrently.
 */
numf_t *numf_scaled_take(numf_t *value, int64_t shift, bool negate);

/**
 * @brief Transfer a temporary owner from its slot while changing only its binary scale and sign.
 * @param[in,out] slot Required owning pointer slot; cleared before transfer, including on failure.
 * Its value may be NULL, a unique finite temporary or a borrowed immortal identity.
 * @param shift Exact binary scale adjustment, checked against the final exponent range.
 * @param negate Whether to reverse the sign, including the sign of zero.
 * @return Transferred owner at its unchanged precision, released with numf_free(), or NULL with
 * ENOMEM/EOVERFLOW for a failed non-NULL transformation. NULL input returns NULL without allocation.
 * Unique digits are never copied; immortal identities are cloned before changing them. No slot address
 * escapes. Independent calls are reentrant; callers must not use a transferred unique owner again.
 */
numf_t *numf_take_scaled(numf_t **slot, int64_t shift, bool negate);

/**
 * @brief Round a bounded double-double approximation without creating an intermediate numerical owner.
 * @param approximation Finite normalised pair whose exact sum is the centre of the supplied enclosure.
 * @param accurate_bits Proved accuracy, from 2 through 120: absolute error is at most
 * 2^(floor(log2(abs(approximation)))-accurate_bits). The caller establishes this mathematical bound.
 * @param precision Valid requested significant binary precision.
 * @param[out] result Required output, changed only when both enclosure endpoints round identically.
 * @return One with an independent persistent numf_free() owner, zero for ambiguous rounding or a pair
 * outside the bounded two-word representation, and minus one with EINVAL/ENOMEM/EOVERFLOW on failure.
 * Zero/non-finite centres decline. No scratch or temporary workspace is retained; immutable calls are reentrant.
 */
int numf_round_qfloat_interval(qfloat_t approximation, unsigned accurate_bits, size_t precision, numf_t **result);

/**
 * @brief Round an exact integer ratio directly, without rounding either component first.
 * @param numerator Borrowed exact integer, unchanged and never retained.
 * @param denominator Borrowed non-zero exact integer of either sign, unchanged and never retained.
 * @param precision Valid significant binary precision, at least one.
 * @return Independent finite owner released with numf_free(), or NULL with EINVAL/EDOM/ENOMEM/EOVERFLOW.
 * Nearest-even quotient/remainder rounding preserves all source bits; zero becomes positive zero.
 * Scratch is released before return and independent immutable calls are reentrant.
 */
numf_t *numf_from_fraction(number_t numerator, number_t denominator, size_t precision);

/**
 * @brief Compute the correctly rounded real square root of an exact integer ratio.
 * @param numerator Borrowed exact integer, unchanged and never retained.
 * @param denominator Borrowed non-zero exact integer, unchanged and never retained; signs may cancel.
 * @param precision Valid significant binary precision.
 * @return Independent finite owner released with numf_free(), or NULL with EINVAL/EDOM/ENOMEM/EOVERFLOW.
 * A negative non-zero ratio is outside the real domain. No approximation of the ratio precedes the
 * integer-root and exact midpoint comparison. Zero becomes positive zero; calls are reentrant.
 */
numf_t *numf_sqrt_fraction(number_t numerator, number_t denominator, size_t precision);

/**
 * @brief Round a positive exact rational root once using division and integer-root witnesses.
 * @param numerator Borrowed exact integer, unchanged and never retained.
 * @param denominator Borrowed non-zero exact integer; signs may cancel to form a positive ratio.
 * @param degree Integer root order from two through one hundred.
 * @param precision Valid non-zero significant result bits, with nearest-even rounding.
 * @return Independent owner released with numf_free(), or NULL with EINVAL for invalid arguments,
 * EDOM for a negative ratio or zero denominator, or ENOMEM/EOVERFLOW on failure. Zero becomes positive
 * zero. An exact guarded root and the two exact remainders settle every halfway without an initial
 * rounded capture of the ratio. No source or scratch escapes; independent immutable calls are reentrant.
 */
numf_t *numf_root_fraction(number_t numerator, number_t denominator, unsigned long degree, size_t precision);

/** @brief Direct floating arithmetic columns, with nearest-even finite results and classified limits. */
typedef enum _numf_operation_t {
    NUMF_ADD, /**< Add two finite values. */
    NUMF_SUBTRACT, /**< Subtract the right value from the left. */
    NUMF_MULTIPLY, /**< Multiply finite values, preserving signed zero. */
    NUMF_DIVIDE, /**< Divide the left value by the right, including classified zero-denominator limits. */
    NUMF_OPERATION_COUNT /**< Exclusive arithmetic-column bound. */
} numf_operation_t;

/**
 * @brief Execute classified floating arithmetic with a single nearest-even finite result rounding.
 * @param left Borrowed immutable first owner, unchanged and never retained.
 * @param right Borrowed immutable second owner, unchanged and never retained.
 * @param operation Valid arithmetic column, selected directly without a growing conditional catalogue.
 * @param precision Requested significant binary result precision, at least one.
 * @return Independent owner released with numf_free(), or NULL with EINVAL/EDOM/ENOMEM/EOVERFLOW.
 * NaN propagates; indeterminate operations produce quiet NaN. A finite non-zero numerator divided
 * by either zero produces signed infinity, while zero divided by zero produces NaN. These are
 * successful classified results, distinct from argument, allocation or exponent-range failures.
 * Eligible results through 53 bits use native double operations. Residual signs settle lower-precision
 * halfway cases without double rounding. Certified exact qfloat operations serve eligible larger results;
 * other precision, exponent or hardware-rounding cases retain word arithmetic. No scratch escapes and calls are reentrant.
 */
numf_t *numf_binary(const numf_t *left, const numf_t *right, numf_operation_t operation, size_t precision);

/**
 * @brief Dispatch validated dyadic operands directly to one finite word-arithmetic kernel.
 * @param left Borrowed valid immutable view, never retained or modified.
 * @param right Borrowed valid immutable view, never retained or modified.
 * @param operation Valid operation column, checked by the owning entry before this call.
 * @param precision Valid significant binary precision, checked before this call.
 * @return Independent finite owner released with numf_free(), or NULL with EDOM/ENOMEM/EOVERFLOW.
 * This controlled interface permits real and complex families to share scaled exact views without
 * including the floating module's private arithmetic header. No source is rounded or decoded again;
 * temporary workspace never escapes and immutable independent calls are reentrant.
 */
numf_t *numf_binary_views(const numf_view_t *left, const numf_view_t *right,
                         numf_operation_t operation, size_t precision);

/**
 * @brief Sum a bounded collection of materialised finite dyadics exactly before one final rounding.
 * @param sources Borrowed array of count immutable finite owners, never retained or modified; NULL entries
 * denote exact zero. The array itself may be NULL only when count is zero.
 * @param count Number of entries, at most8192 for this bounded native work path.
 * @param precision Valid significant result budget, unchanged together with process defaults and host mode.
 * @param[out] result Required fresh destination assigned an independent numf_free() owner only on success.
 * @return One on success, zero for an exponent span above65536 bits or a longer collection, and minus one
 * with EINVAL/ENOMEM/EOVERFLOW on failure. Decline/failure preserves result. Positive and negative words
 * accumulate separately, retaining every cancellation bit; the final difference rounds once to nearest-even.
 * No temporary address escapes; a retained workspace owner must be escaped normally. Immutable calls are reentrant.
 */
int numf_sum_work(const numf_t *const *sources, size_t count, size_t precision, numf_t **result);

/**
 * @brief Form a*b+c*d or a*b-c*d from complete finite operands with one final nearest-even rounding.
 * @param a Borrowed first multiplicand, unchanged and never retained.
 * @param b Borrowed second multiplicand, allowed to alias any other source.
 * @param c Borrowed third multiplicand, unchanged and never retained.
 * @param d Borrowed fourth multiplicand, unchanged and never retained.
 * @param subtract True to subtract the second exact product; false to add it.
 * @param precision Valid non-zero significant-bit result budget, independent of the source budgets.
 * @return Independent finite owner released with numf_free(), or NULL with EINVAL/ENOMEM/EOVERFLOW.
 * Exact product spans occupy bounded automatic scratch or one released scratch allocation; intermediate
 * finite products are neither allocated nor rounded. Unrepresentable non-zero product scales fail even
 * if later cancellation could restore range. Large exponent gaps use the ordinary bounded addition
 * policy. Workspace owners require normal capture/escape before publication. Sources, defaults and
 * host rounding stay unchanged; immutable disjoint calls are reentrant.
 */
numf_t *numf_product_sum(const numf_t *a, const numf_t *b, const numf_t *c, const numf_t *d,
                         bool subtract, size_t precision);

/**
 * @brief Combine two exact products of already validated immutable finite views with one result rounding.
 * @param a Borrowed valid first dyadic view, unchanged and never retained.
 * @param b Borrowed valid second view; its words may alias any other source.
 * @param c Borrowed valid third view, unchanged and never retained.
 * @param d Borrowed valid fourth view, unchanged and never retained.
 * @param subtract True to subtract the second product; false to add it.
 * @param precision Valid significant result budget established by the enclosing owner.
 * @return Independent numf_free() owner, or NULL with ENOMEM/EOVERFLOW. The caller proves valid
 * views and precision; source decoding and validation are not repeated. Exact product scratch,
 * product-scale limits, nearest-even rounding, workspace escape and immutable reentrancy follow
 * numf_product_sum(). The views and all borrowed digits need remain live only until return.
 */
numf_t *numf_product_sum_views(const numf_view_t *a, const numf_view_t *b,
                               const numf_view_t *c, const numf_view_t *d, bool subtract, size_t precision);

/**
 * @brief Multiply an original finite owner by a decimal power with one final nearest-even rounding.
 * @param source Borrowed live ordinary or named finite owner, unchanged and never retained.
 * @param exponent Signed decimal exponent, including INT64_MIN; final binary scales must remain representable.
 * @param precision Valid non-zero requested significant bits; ordinary source digits are preserved.
 * @return Independent numf_free() owner following the calling workspace, or NULL with
 * EINVAL/ENOMEM/EOVERFLOW/ERANGE. Escaping callers use numf_escape() or ordinary numerical publication;
 * internally guarded work persists its result before its own workspace closes.
 * Short exact powers use native or exact word operations; larger factors have an explicit accumulated
 * radius and identical rounded endpoints. Exact factors settle dyadic ties directly. Named sources
 * regenerate, while a separate binary scale prevents exponent-sized integer allocation for finite
 * work. Exhausted refinement reports ERANGE. Sources, defaults and host mode stay unchanged;
 * borrowed scratch is never retained and immutable disjoint calls are reentrant.
 */
numf_t *numf_scaled_decimal(const numf_t *source, int64_t exponent, size_t precision);

/**
 * @brief Round a finite stored dyadic at a decimal place or significant-digit boundary without expanding its exponent.
 * @param source Borrowed ordinary finite owner, unchanged and never retained. Named snapshots must first
 * be captured at their public precision; their stored digits, rather than regenerating identities, are used.
 * @param parameter Signed decimal places when significant is false, otherwise a positive digit count.
 * @param significant Select significant-digit counting independently of the source's separate exponent.
 * @param precision Valid positive result precision, normally the source's retained binary budget.
 * @param[out] display Optional presentation destination, written only on success: exact for zero decimal
 * places, floating otherwise, or inherit for a zero significant-digit source. No numerical conversion
 * follows from this metadata; the owning facade resolves inherited presentation from its source.
 * @return Independent numf_free() owner, or NULL with EINVAL/ENOMEM/EOVERFLOW/ERANGE. Decimal integer
 * halves round away from zero before the final nearest-even binary capture. An exact bounded midpoint
 * fallback belongs to the numerical facade; unresolved enclosure endpoints report ERANGE. Signed zeros
 * survive, no source/default/host-mode changes occur, and independent immutable calls are reentrant.
 */
numf_t *numf_round_decimal(const numf_t *source, int64_t parameter, bool significant, size_t precision,
                          num_display_t *display);

/**
 * @brief Round a live floating value to an integer using its stored precision and complete canonical digits.
 * @param source Borrowed live owner, unchanged and never retained; named sources capture at public precision.
 * @param operation Zero for floor, one for ceiling or two for halves away from zero.
 * @return Independent numf_free() owner, or NULL with EINVAL/ENOMEM/EOVERFLOW. Floating zero signs,
 * non-finite classes and precision survive; workspace results require ordinary escape before retention.
 * Defaults and the host rounding mode remain unchanged; immutable independent calls are reentrant.
 */
numf_t *numf_integral_round(const numf_t *source, unsigned operation);

/**
 * @brief Combine a finite float with a canonical exact rational, rounding only the final result.
 * @param floating Borrowed live finite owner, unchanged and never retained.
 * @param numerator Borrowed exact integer numerator, coprime to denominator; zero requires denominator one.
 * @param denominator Borrowed positive exact integer denominator in canonical reduced form.
 * @param operation Valid finite arithmetic column.
 * @param reversed False for floating OP rational, true for rational OP floating.
 * @param precision Valid significant binary result precision.
 * @return Independent finite owner released with numf_free(), or NULL with EINVAL/EDOM/ENOMEM/EOVERFLOW.
 * Exact inputs are never rounded before the operation. Large exponent gaps use proved rounding-tail bounds
 * without storage proportional to the gap. Scratch never escapes; independent immutable calls are reentrant.
 */
numf_t *numf_binary_fraction(const numf_t *floating, number_t numerator, number_t denominator,
                            numf_operation_t operation, bool reversed, size_t precision);

/**
 * @brief Compute a finite non-negative square root with one exact nearest-even rounding decision.
 * @param value Borrowed immutable finite input, unchanged and never retained; negative zero is accepted.
 * @param precision Requested non-zero significant binary precision.
 * @return Independent owner released with numf_free(), or NULL with EINVAL/EDOM/ENOMEM/EOVERFLOW.
 * Negative non-zero inputs are outside the real domain. Eligible results through 53 bits use native double
 * square root, with a squared residual resolving lower-precision halfway cases. Other inputs use integer
 * roots and exact midpoint comparisons; no approximate seed determines rounding and no scratch escapes.
 * Independent immutable calls are reentrant and signed zero is preserved.
 */
numf_t *numf_sqrt(const numf_t *value, size_t precision);

/**
 * @brief Compute the correctly rounded real square root of a finite value's absolute magnitude.
 * @param value Borrowed immutable finite owner or named constant, never modified or retained.
 * @param precision Valid non-zero significant binary result budget, established before allocation.
 * @return Independent positive finite owner released with numf_free(), or NULL with EINVAL/ENOMEM/EOVERFLOW.
 * Named values materialise at the requested precision, retaining their complete available generation;
 * the magnitude is not rounded or copied before the root. Either signed zero becomes positive zero.
 * This controlled real-to-complex promotion helper retains no scratch and is reentrant.
 */
numf_t *numf_sqrt_absolute(const numf_t *value, size_t precision);

/**
 * @brief Round a moderate-order real root of a finite captured value using an exact integer witness.
 * @param value Borrowed immutable finite owner, never modified or retained; negative non-zero values
 * are rejected except for the existing real cube-root magnitude policy at degree three.
 * @param degree Integer root order from two through one hundred.
 * @param precision Valid positive significant result bits, with nearest-even rounding.
 * @return Independent owner released with numf_free(), or NULL with EINVAL/EDOM/ENOMEM/EOVERFLOW.
 * Source truncation and the exact integer-root remainder provide guard and sticky bits. No approximate
 * seed determines rounding. Orders two and three retain their specialised kernels. Zero keeps a negative
 * sign only for an odd order; defaults and host rounding mode remain unchanged. Named operands are
 * materialised at their current precision; callers recapture their identity when requesting wider work.
 * Principal complex promotion belongs to the public real/complex dispatcher. Calls are reentrant.
 */
numf_t *numf_root(const numf_t *value, unsigned long degree, size_t precision);

/**
 * @brief Round a bounded Euclidean norm directly from exact squared significands.
 * @param left Borrowed finite component, unchanged and never retained; its sign is ignored.
 * @param right Borrowed finite component, unchanged and never retained; its sign is ignored.
 * @param precision Valid requested significant binary precision, with nearest-even rounding.
 * @param[out] result Required destination changed only on success; release its owner with numf_free().
 * @return One for an independent correctly rounded norm, zero when significand or exponent bounds require
 * a wider caller path, or minus one with EINVAL/ENOMEM/EOVERFLOW on failure. Uses bounded automatic scratch
 * without intermediate floating owners or premature square rounding. Immutable calls are reentrant.
 */
int numf_hypot_bounded(const numf_t *left, const numf_t *right, size_t precision, numf_t **result);

/**
 * @brief Round a bounded Euclidean norm from finite component views already inspected by the caller.
 * @param left Borrowed canonical finite magnitude view, unchanged and never retained; signs are ignored.
 * @param right Borrowed canonical finite magnitude view with the same lifetime requirements.
 * @param precision Valid significant output bits, independent of the captured source budgets.
 * @param[out] result Required destination assigned only on success; release with numf_free().
 * @return One for an independent correctly rounded norm, zero when word or exponent bounds require
 * the wider norm path, or minus one with EINVAL/ENOMEM/EOVERFLOW. Non-empty views require readable,
 * normalised words; zero views permit NULL words. No source, default or host-mode change occurs.
 * Independent immutable views and disjoint destinations permit reentrant calls.
 */
int numf_hypot_bounded_views(const numf_view_t *left, const numf_view_t *right, size_t precision, numf_t **result);

/**
 * @brief Round a Euclidean norm using already captured finite dyadic component views.
 * @param components Borrowed readable array of canonical finite views, unchanged and never retained.
 * Non-empty views require significant readable words; empty views may have NULL words. Signs are ignored.
 * @param count Readable component count, from one through four.
 * @param precision Valid significant output budget, independent of the captured source budgets.
 * @return Independent nearest-even owner released with numf_free(), or NULL with
 * EINVAL/ENOMEM/EOVERFLOW/ERANGE. Zero returns positive zero. Exponent-safe scaling and exact midpoint
 * resolution preserve small coordinates. Sources, defaults and host mode remain unchanged; immutable
 * independent inputs permit reentrant calls. Views must outlive the call, never the returned owner.
 */
numf_t *numf_norm_views(const numf_view_t components[], size_t count, size_t precision);

/**
 * @brief Round a Euclidean norm of one through four captured finite dyadic coordinates.
 * @param components Borrowed array of count live materialised owners, unchanged and never retained.
 * The caller materialises named identities at its chosen working budget before entering this kernel.
 * @param count Number of readable coordinates, from one through four; signs are ignored.
 * @param precision Valid non-zero significant result bits, using nearest-even rounding.
 * @return Independent non-negative owner released with numf_free(), or NULL with EINVAL/ENOMEM/EOVERFLOW.
 * Guarded endpoint agreement certifies ordinary cases; exact squared words settle ambiguous ties.
 * Exponent scaling occurs before products. No partial scratch escapes; immutable calls are reentrant.
 */
numf_t *numf_norm(const numf_t *const components[], size_t count, size_t precision);

/**
 * @brief Clone and round an existing finite value to a new precision.
 * @param value Borrowed live owner, unchanged and never retained.
 * @param precision Requested significant bits; ordinary values retain their stored value when precision rises.
 * @return Independent owner released with numf_free(), or NULL with EINVAL/ENOMEM/EOVERFLOW.
 * Named constants and their owned snapshots regenerate from their identities at the new budget.
 * Ordinary values cannot reconstruct discarded information; signed zero/exponent are retained. Calls are reentrant.
 */
numf_t *numf_with_precision(const numf_t *value, size_t precision);

/**
 * @brief Borrow a finite value's exact dyadic components without exposing its owner layout.
 * @param value Borrowed live finite value, unchanged; named constants materialise at current default precision.
 * @param view Required destination; ordinary views expire with their owner and named views have process lifetime.
 * @return True on success, false with EINVAL for NULL arguments or ENOMEM/EOVERFLOW during lazy named generation.
 * Ordinary views allocate nothing; a named cache grows only when needed. No ownership is transferred.
 * Concurrent read-only views are independent; ordinary owners must remain unchanged while views are used.
 */
bool numf_borrow(const numf_t *value, numf_view_t *view);

/**
 * @brief Borrow an ordinary finite view with one storage inspection and no constant generation.
 * @param value Borrowed floating representation or NULL, unchanged and never retained.
 * @param[out] view Required fresh destination, written only when ordinary finite digits are available.
 * @return True on acceptance; false for invalid, named or non-finite storage with view unchanged.
 * Borrowed words expire with value. No allocation, ownership, errno, default or host-mode change occurs;
 * independent immutable calls are reentrant.
 */
bool numf_borrow_ordinary(const numf_t *value, numf_view_t *view);

/**
 * @brief Capture four ordinary finite representations without repeated owning entry calls.
 * @param values Borrowed four-element array of live representations or NULL entries; never retained.
 * @param[out] views Required four-element destination; unspecified on decline, complete on success.
 * @return True when all four finite non-named views are available, otherwise false without allocation,
 * constant generation, errno, default or host-mode changes. Words borrow their respective sources,
 * including inline source envelopes, which must remain live and unchanged while views are used.
 * No ownership transfers; immutable sources and disjoint destinations permit reentrant calls.
 */
bool numf_borrow_ordinary_four(const numf_t *const values[4], numf_view_t views[4]);

/**
 * @brief Release one manually owned finite floating-point value.
 * @param value Owned or shared named numf value, or NULL; ordinary views expire when their owner is released.
 * @return Nothing. Named objects remain alive; ordinary double release is invalid.
 * Independently owned values may be released concurrently.
 */
void numf_free(numf_t *value);

/** @brief Clone an ordinary float independently or reuse an immutable named constant.
 * @param value Borrowed valid float or NULL, unchanged and not consumed.
 * @return Owner released with numf_free(), shared immortal alias, or NULL on invalid input/allocation failure.
 * Named aliases preserve identity and follow default precision; ordinary copies retain stored precision.
 */
numf_t *numf_clone(const numf_t *value);

/** @brief Recognise a named finite object without materialising its digits.
 * @param value Borrowed float or NULL, unchanged. @return True only for shared named storage.
 * No reference counting, allocation or synchronisation is required.
 */
bool numf_is_immortal(const numf_t *value);

/**
 * @brief Recognise materialised ordinary storage without accepting regenerating or immortal descriptors.
 * @param value Borrowed floating owner or NULL, unchanged and never retained.
 * @return True for ordinary finite or classified storage, including embedded/workspace owners; false
 * for NULL, named snapshots or permanent descriptors. No allocation, cache generation, precision,
 * errno or host-mode change occurs. The result transfers no ownership and immutable calls are reentrant.
 */
bool numf_is_ordinary(const numf_t *value);

/**
 * @brief Make a finite owner independent of its temporary region before it escapes or enters a cache.
 * @param value Required writable address of a live finite owner; replaced only on success.
 * @return True with ordinary persistent ownership, or false with EINVAL/ENOMEM retaining the old owner.
 * Persistent owners and immortal descriptors are unchanged. Temporary digits are copied exactly and their
 * old borrowed addresses remain valid only until the surrounding workspace ends. Release the resulting
 * owner with numf_free(); no reference counting or precision change occurs. Independent addresses are reentrant.
 */
bool numf_escape(numf_t **value);

/**
 * @brief Query aligned storage needed for a finite component embedded in another numerical owner.
 * @param value Borrowed materialised finite operand, unchanged and never retained.
 * @return Positive byte count, rounded to alignof(max_align_t), or zero with EINVAL/EOVERFLOW for
 * invalid input or a shared immortal descriptor. No allocation occurs and immutable calls are reentrant.
 * The byte count exposes no layout; the module's embedding functions alone initialise component spans.
 */
size_t numf_embedded_size(const numf_t *value);

/**
 * @brief Copy one finite component into independently supplied parent-owned storage.
 * @param value Borrowed materialised finite operand, unchanged and never retained.
 * @param storage Required span aligned to alignof(max_align_t), disjoint from value and its digits.
 * @param capacity Writable bytes, at least numf_embedded_size(value).
 * @return Embedded component, or NULL with EINVAL/EOVERFLOW without writing an invalid span. No allocation
 * occurs. The parent must retain the span throughout every borrowed access and release it only after
 * destroying its component handles. numf_free() does not release this span; clones are ordinary independent
 * owners. Never transfer a borrowed embedded component out of its parent without cloning it first.
 * All numeric bits, precision, identity and signed zero are preserved; disjoint calls are reentrant.
 */
numf_t *numf_copy_embedded(const numf_t *value, void *storage, size_t capacity);

/**
 * @brief Allocate one parent block and copy two independently typed finite components into its trailing storage.
 * @param prefix Required parent-owned leading bytes; component storage starts at the next max_align_t boundary.
 * @param real Borrowed materialised real component, unchanged and never retained; may equal imaginary.
 * @param imaginary Borrowed materialised imaginary component, unchanged and never retained.
 * @param[out] real_copy Required output for the real embedded copy; written only on success.
 * @param[out] imaginary_copy Required distinct output for the imaginary embedded copy; written only on success.
 * @param[out] release_components Optional output, true when component destruction must release auxiliary caches.
 * @return Allocated parent base, with its prefix uninitialised, or NULL with EINVAL/ENOMEM/EOVERFLOW and
 * both outputs unchanged. Release component handles first, then this base with num_owned_release(); numf_free()
 * does not release embedded spans. Sources must outlive the call only. Private layouts remain confined
 * to this module, no numerical precision is changed, and independent calls are reentrant.
 */
void *numf_allocate_embedded_pair(size_t prefix, const numf_t *real, const numf_t *imaginary,
                                  numf_t **real_copy, numf_t **imaginary_copy, bool *release_components);

/**
 * @brief Round two exact Cartesian sums directly into one parent allocation.
 * @param prefix Leading parent-owned bytes, rounded up to max_align_t alignment.
 * @param sources Four validated finite views ordered left real/imaginary, then right real/imaginary.
 * Their original digits remain live during this call only and are never retained.
 * @param subtract Subtract the right Cartesian pair when true; otherwise add it.
 * @param precision Valid significant-bit budget for each nearest-even result coordinate.
 * @param[out] parent Required fresh destination receiving the allocation with its prefix uninitialised.
 * @param[out] real Required fresh destination receiving an embedded real component on acceptance.
 * @param[out] imaginary Required distinct destination receiving the embedded imaginary component.
 * @param[out] zeros Required two-element recipe destination, written only on return two.
 * @return One on embedded acceptance, two for two inline-eligible exact zeros whose signs are written
 * to zeros without allocating or changing other outputs, zero when either exact alignment exceeds 260
 * scratch words, or minus one with ENOMEM/EOVERFLOW. Release an accepted parent with
 * num_owned_release() after its component views expire; neither embedded coordinate is freed separately. No scratch
 * escapes, host/default precision is unchanged, and immutable independent calls are reentrant.
 */
int numf_allocate_sum_pair(size_t prefix, const numf_view_t sources[4], bool subtract, size_t precision,
                            void **parent, numf_t **real, numf_t **imaginary, numf_literal_t zeros[2]);

/**
 * @brief Clone two floating representations into one parent, retaining permanent descriptors by identity.
 * @param prefix Required leading parent bytes, rounded up to max_align_t alignment.
 * @param real Borrowed live floating representation, unchanged; may equal imaginary.
 * @param imaginary Borrowed live floating representation, unchanged.
 * @param signs Bit zero reverses the real sign and bit one reverses the imaginary sign. Non-zero
 * masks require ordinary, non-named components; zero preserves named clone semantics.
 * @param[out] real_copy Required fresh destination, assigned only on success.
 * @param[out] imaginary_copy Required distinct fresh destination, assigned only on success.
 * @param[out] release_components Optional output, true when component destruction must release auxiliary caches.
 * @return Parent base released with num_owned_release(), or NULL with EINVAL/ENOMEM/EOVERFLOW, leaving outputs unchanged.
 * Ordinary and named-snapshot digits are copied into parent-owned trailing storage; permanent descriptors
 * remain shared immutable identities and retain their growing precision policy. No temporary or ordinary
 * source address escapes. Embedded pi recipes require numf_free() to release their auxiliary generations;
 * other embedded or permanent components require no release. Free the parent after its handles expire. Numerical budgets, source/defaults and
 * host mode stay unchanged. No reference counting is used and immutable calls are reentrant.
 */
void *numf_allocate_cloned_pair(size_t prefix, const numf_t *real, const numf_t *imaginary, unsigned signs,
                                numf_t **real_copy, numf_t **imaginary_copy, bool *release_components);

/** @brief Completed decimal pair with a single owning parent and independent embedded coordinates. */
typedef struct _numf_decimal_pair_t {
    void *parent; /**< Parent allocation; initialise its prefix, then num_owned_release() after all views expire. */
    numf_t *real; /**< Embedded real coordinate; valid until parent is released and never freed separately. */
    numf_t *imaginary; /**< Embedded imaginary coordinate, with the same parent lifetime. */
    bool real_zero; /**< The original real coordinate was finite zero and retains its presentation policy. */
    bool imaginary_zero; /**< The original imaginary coordinate was finite zero. */
} numf_decimal_pair_t;

/**
 * @brief Try decimal scaling with both rounded coordinates constructed directly in their final parent.
 * @param prefix Required leading parent bytes, rounded up to max_align_t alignment.
 * @param real Borrowed valid floating source, unchanged; permanent classified descriptors are admitted.
 * @param imaginary Borrowed valid floating source, unchanged; may equal real.
 * @param exponent Signed decimal exponent, including INT64_MIN for classified or zero coordinates.
 * @param precision Valid collective result budget, or zero to observe both original component budgets once.
 * @param[out] result Required fresh owning description, assigned only on success.
 * @return One on acceptance, zero when finite work needs the general decimal kernel, or minus one with
 * EINVAL/ENOMEM/EOVERFLOW on failure. Decline/failure preserves result. Special values retain their class;
 * zeros keep their original budgets and signs. Other admitted values use the shared correctly rounded
 * binary64 decimal operation at53 bits. Named finite values decline. Scratch never escapes, every
 * ordinary coordinate is embedded in the single parent, no source/default/host-mode changes occur,
 * and immutable calls are reentrant. Use num_owned_release() after the parent's borrowed handles expire.
 */
int numf_allocate_decimal_pair(size_t prefix, const numf_t *real, const numf_t *imaginary,
                               int exponent, size_t precision, numf_decimal_pair_t *result);

/**
 * @brief Round two floating coordinates directly into one independently allocated Cartesian parent.
 * @param prefix Parent-owned leading bytes, rounded up to max_align_t alignment.
 * @param real Borrowed ordinary floating source, unchanged and never retained; may equal imaginary.
 * @param imaginary Borrowed ordinary floating source, unchanged and never retained; named identities are excluded.
 * @param operation Valid integer-rounding index: zero for floor, one for ceiling, two for halves away.
 * @param[out] real_copy Required fresh destination for the embedded rounded real coordinate.
 * @param[out] imaginary_copy Required distinct fresh destination for the imaginary coordinate.
 * @return Parent base with uninitialised prefix, or NULL with ENOMEM/EOVERFLOW or constant-generation failure.
 * Callers validate sources, operation and destinations. Each coordinate retains its own precision,
 * zero sign and non-finite class. Components borrow this parent and require cloning before export;
 * release the parent with num_owned_release(). No temporary owner, precision-default or host-mode change occurs.
 * Separate immutable calls with disjoint destinations are reentrant.
 */
void *numf_allocate_integral_pair(size_t prefix, const numf_t *real, const numf_t *imaginary,
                                  unsigned operation, numf_t **real_copy, numf_t **imaginary_copy);

/**
 * @brief Allocate a parent and initialise two embedded rounded values or discrete limit recipes.
 * @param prefix Parent-owned leading bytes; components start at the next max_align_t boundary.
 * @param real Borrowed materialised real snapshot at precision, or NULL to use literals[0].
 * @param imaginary Borrowed materialised imaginary snapshot at precision, or NULL to use literals[1].
 * @param literals Required two-element semantic recipe array; a non-NULL source ignores its recipe.
 * @param precision Supported binary precision retained by both components; sources must already match it.
 * @param[out] real_copy Required destination for the embedded real value, changed only on success.
 * @param[out] imaginary_copy Required distinct destination for the embedded imaginary value.
 * @return Parent base with uninitialised prefix, or NULL with EINVAL/ENOMEM/EOVERFLOW and unchanged outputs.
 * Finite recipes admit only zero, one or two; immortal sources are invalid. Sources and recipes need outlive
 * only this call. Destroy component handles before num_owned_release() of the parent; numf_free() does not release
 * embedded spans. No source, precision default or host mode is changed; immutable calls are reentrant.
 */
void *numf_allocate_result_pair(size_t prefix, const numf_t *real, const numf_t *imaginary,
                                const numf_literal_t literals[2], size_t precision,
                                numf_t **real_copy, numf_t **imaginary_copy);

/**
 * @brief Allocate two final embedded discrete limits whose semantic recipes and precision are already validated.
 * @param prefix Parent-owned leading bytes; the allocator checks its alignment and size arithmetic.
 * @param literals Required two-element array of finite zero/unit/two, signed infinity or quiet NaN recipes.
 * @param precision Supported significant-bit budget, established by the caller's live original operands.
 * @param[out] real_copy Required real-component destination, distinct from imaginary_copy.
 * @param[out] imaginary_copy Required imaginary-component destination; both outputs change only on success.
 * @return Parent base with uninitialised prefix, or NULL with ENOMEM/EOVERFLOW. Callers establish the
 * recipe, precision and destination preconditions. Destroy component handles before num_owned_release() of the parent;
 * embedded spans are not released by numf_free(). No source, default, errno-on-success or host-mode
 * changes occur; independently owned constructions are reentrant.
 */
void *numf_allocate_literal_pair(size_t prefix, const numf_literal_t literals[2], size_t precision,
                                  numf_t **real_copy, numf_t **imaginary_copy);

/**
 * @brief Recognise an immutable constant identity without constructing its public numerical handle.
 * @param value Borrowed finite owner or NULL, unchanged and never retained.
 * @return True for a shared named descriptor or an owned named snapshot; false for ordinary values and NULL.
 * This allocation-free query keeps precision-growing constant evaluation separate from ordinary borrowed
 * arithmetic. It does not materialise digits, change ownership or synchronise; immutable calls are reentrant.
 */
bool numf_is_named(const numf_t *value);

/**
 * @brief Identify a floating source with an independently owned exact pi-factor recipe.
 * @param value Borrowed floating source or NULL, unchanged and never retained.
 * @return True only for an owned recipe. No allocation, numerical evaluation or errno change occurs.
 * Such sources may own auxiliary caches and require numf_free() before their enclosing storage expires.
 */
bool numf_is_pi_recipe(const numf_t *value);

/**
 * @brief Construct a precision-aware rational multiple of pi from an exact scalar coefficient.
 * @param factor Borrowed exact integer or rational coefficient, unchanged and never retained.
 * @param precision Required non-zero significant-bit policy, retained independently of later defaults.
 * @return Independent numf_free() owner, or NULL with EINVAL/ENOMEM/EOVERFLOW. Zero produces ordinary
 * zero; recognised catalogue factors retain their names. Other factors own their exact coefficient and
 * numerical cache; numf_escape() remains safe. No ordinary approximate value is promoted to a named angle.
 */
numf_t *numf_from_pi_factor(number_t factor, size_t precision);

/**
 * @brief Retrieve the exact rational coefficient of a proven multiple of pi.
 * @param value Borrowed floating source, unchanged and never retained.
 * @param[out] factor Required fresh output, assigned an independent num_destroy() owner on recognition.
 * @return One on success, zero with output and errno unchanged for another source, or minus one with
 * EINVAL/ENOMEM/EOVERFLOW on failure. No rounded comparison, default or host-mode change occurs.
 */
int numf_pi_factor(const numf_t *value, number_t *factor);

/**
 * @brief Inspect the exact twelfth-turn index of a pi angle modulo two pi.
 * @param value Borrowed live source, unchanged and never retained.
 * @param[out] cycle Required output receiving an index in [0,23] on success.
 * @return True when provenance proves an integral multiple of pi/12, false otherwise with output
 * unchanged. Inspection performs no allocation or cache generation and does not change errno.
 */
bool numf_pi_cycle(const numf_t *value, unsigned *cycle);

/**
 * @brief Borrow guarded ordinary digits for a named source's decimal enclosure.
 * @param value Borrowed named source, unchanged except for immutable cache growth.
 * @param minimum Minimum significant bits of the returned point.
 * @return Borrowed ordinary finite owner valid while value remains alive, or NULL with a native error.
 * Shared catalogue generations remain valid for process lifetime; owned pi generations expire with
 * their owner. Defaults and host rounding remain unchanged; immutable concurrent borrowing is supported.
 */
const numf_t *numf_named_guarded_borrow(const numf_t *value, size_t minimum);

/**
 * @brief Preserve a proven pi factor when multiplying or dividing by an exact scalar.
 * @param floating Borrowed live floating source, unchanged and never retained.
 * @param numerator Borrowed exact scalar numerator, unchanged and never retained.
 * @param denominator Borrowed positive exact denominator, unchanged and never retained.
 * @param operation Valid concrete arithmetic operation.
 * @param reversed Whether the exact scalar precedes the floating source.
 * @param precision Required result significant-bit policy.
 * @param[out] result Fresh required slot, assigned a numf_free() owner on success or NULL on failure.
 * @return One on recognition, zero with output unchanged for another operation or source, or minus one
 * with EINVAL/ENOMEM/EOVERFLOW. Exact zero retains zero; reversed division is not linear in pi.
 */
int numf_pi_mixed(const numf_t *floating, number_t numerator, number_t denominator,
                  numf_operation_t operation, bool reversed, size_t precision, numf_t **result);

/**
 * @brief Read the precision of an ordinary positive non-zero owner inside a binary resource bound.
 * @param value Borrowed finite owner or NULL, unchanged and never retained; named identities decline.
 * @param maximum_top Largest admitted leading binary exponent, counting the most significant bit as one.
 * @param[out] precision Required destination, assigned the stored significant precision only on success.
 * @return True for an ordinary positive non-zero value whose leading exponent does not exceed maximum_top;
 * false otherwise, preserving the destination and errno. No materialisation, allocation, ownership transfer
 * or source/default/host-mode change occurs. Concurrent immutable queries are reentrant.
 */
bool numf_positive_ordinary_precision(const numf_t *value, __int128 maximum_top, size_t *precision);

/**
 * @brief Test mathematical integrality directly from canonical finite storage.
 * @param value Borrowed finite owner, immutable and never retained; NULL is permitted.
 * @return True for an ordinary zero or integral dyadic, false for a fractional value, NULL or any
 * named non-integral identity, even when its low-precision snapshot rounds to an integer. The query
 * allocates nothing, does not materialise constants or alter errno, precision, ownership or the floating
 * environment. Concurrent immutable queries are safe; the owner must remain live throughout the call.
 */
bool numf_is_integer(const numf_t *value);

/** @brief Borrow digits for an operation's selected precision without rounding ordinary inputs.
 * @param value Borrowed finite value, unchanged and not retained.
 * @param precision Valid non-zero operation precision; shared constants regenerate to at least this budget.
 * @param view Required output, written only on success.
 * @return True with an immutable view, or false with EINVAL/ENOMEM/EOVERFLOW preserving view.
 * Named views remain valid for process lifetime; ordinary views expire with their owner.
 */
bool numf_borrow_prec(const numf_t *value, size_t precision, numf_view_t *view);

/** @brief Recover the shared public identity carried by a named finite value or owned constant snapshot.
 * @param value Borrowed float or NULL, unchanged. @return Shared handle, or invalid for an unnamed value.
 * The result has process lifetime, is not scope-owned, and must never be mutated through a global address.
 * This query allocates nothing, never materialises digits and leaves errno unchanged.
 */
number_t numf_immortal_handle(const numf_t *value);
