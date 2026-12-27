/**
 * @file numf_arithmetic.h
 * @brief Private rounding-tail and validated word-view dispatch for finite arithmetic.
 *
 * The finite owner, arithmetic and mathematical families consume these declarations. Neither storage layouts
 * nor dispatch controllers escape. Public numerical callers use number-t.h; controlled consumers borrow
 * dyadic views through number_float.h. Integer-rounding entries share their numerical owner
 * and publication contracts with the module's native wrappers.
 */
#pragma once
#if !defined(MARS_NUMF_ARITHMETIC_INTERNAL_ACCESS) && \
    (!defined(__INTELLISENSE__) || !defined(__INCLUDE_LEVEL__) || __INCLUDE_LEVEL__ > 0)
#error "Define MARS_NUMF_ARITHMETIC_INTERNAL_ACCESS immediately before this header"
#endif

#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>

#define MARS_NUMBER_FLOAT_INTERNAL_ACCESS
#include "number_float.h"

/**
 * @brief Try allocation-free correctly rounded binary64 decimal scaling of an original dyadic view.
 * @param source Borrowed validated finite view, unchanged; its words remain live during the call.
 * @param exponent Signed decimal exponent, including INT64_MIN.
 * @param precision Requested result budget; only exactly53 bits are admitted.
 * @param[out] result Required signed binary64 destination, written only on acceptance.
 * @return True for an admitted one-word source of at most53 stored bits; false otherwise, leaving
 * result unchanged. Exact binary powers translate a pre-rounded decimal factor's exponent through
 * magnitude55, independently of the host mode, provided the final binary64 result is normal. Other
 * sources require an exactly representable factor through magnitude22 and normal-range nearest-even
 * hardware arithmetic. Both routes provide a single nearest-even rounding. No allocation, ownership,
 * input/default or host-mode change occurs; calls are reentrant.
 */
bool numf_decimal_native_result(const numf_view_t *source, int64_t exponent, size_t precision, double *result);

/**
 * @brief Recognise a positive binary power and round its exact base-two logarithm directly.
 * @param value Borrowed validated finite owner or named descriptor, unchanged and never retained.
 * @param precision Valid non-zero significant binary result budget, established by the caller.
 * @param[out] result Required output; unchanged on a declined identity, otherwise an owner or NULL on failure.
 * Release a successful independent owner with numf_free().
 * @return One on success, zero for named values or an input outside this exact identity, or minus one on
 * ENOMEM/EOVERFLOW. Named generations retain their ordinary mathematical evaluation rather than
 * treating their rounded digits as an exact binary-power identity. Signed integer exponents, including
 * INT64_MIN, retain all their bits until nearest-even rounding. No source or scratch address escapes;
 * the floating environment is unchanged and independent immutable calls are reentrant.
 */
int numf_binary_logarithm_exact(const numf_t *value, size_t precision, numf_t **result);

/**
 * @brief Capture canonical bounded digits after their exact precision rounding has completed.
 * @param magnitude Canonical unsigned magnitude, odd unless zero, passed by value and never retained.
 * @param bits Exact significant bit count from zero through 128; zero if and only if magnitude is zero.
 * @param scale Canonical signed binary scale, established by the rounding caller.
 * @param negative Result sign, preserved for zero.
 * @param precision Valid positive significant-bit budget, at least bits, established by the caller.
 * @return Independent finite owner released with numf_free(), or NULL with ENOMEM/EOVERFLOW.
 * Storage/cache selection and temporary lifetime policy remain in the owner; no input storage is borrowed.
 * Independent calls are reentrant and allocate only the final result.
 */
numf_t *numf_capture_short_value(unsigned __int128 magnitude, size_t bits, int64_t scale,
                                  bool negative, size_t precision);

/**
 * @brief Report an unrepresentable canonical scale detected by the native bounded rounding kernel.
 * @return NULL after setting this thread's errno to EOVERFLOW. No allocation, retained scratch,
 * numerical input modification or floating-environment change occurs. Calls are reentrant.
 */
numf_t *numf_capture_overflow(void);

/**
 * @brief Fuse bounded neighbouring significands with the owning finite rounding plan.
 * @param high Borrowed validated finite view with the greater binary scale, unchanged and never retained.
 * @param low Borrowed validated finite view at the smaller scale, unchanged and never retained.
 * @param shift Exact positive scale difference from one through 63, established by the caller.
 * @param subtract Subtract the low magnitude from the shifted high magnitude when true; otherwise add.
 * @param negative Sign of the high-scale term; a negative difference reverses it, and exact zero is positive.
 * @param precision Valid significant binary result budget, established by the arithmetic caller.
 * @return Independent owner released with numf_free(), or NULL with ENOMEM/EOVERFLOW. Both views must
 * have the same non-zero word count, at most 128, and canonical non-zero high words. Exact guard/sticky
 * rounding and exponent checks are preserved; scratch is automatic and independent calls are reentrant.
 */
numf_t *numf_sum_shifted_views(const numf_view_t *high, const numf_view_t *low, unsigned shift,
                               bool subtract, bool negative, size_t precision);

/**
 * @brief Accumulate both coordinates of two validated finite dyadic pairs exactly.
 * @param sources Four borrowed canonical views in real/imaginary left, real/imaginary right order;
 * their words must outlive the returned views. Sources are unchanged and never retained.
 * @param subtract Subtract the right coordinates when true; otherwise add them.
 * @param scratch Independent writable storage for twice capacity words; NULL when capacity is zero.
 * Each accepted view may borrow its own capacity-word half or the original source words.
 * @param capacity Writable words per coordinate; insufficient alignment space declines without allocation.
 * @param[out] result Two required views, meaningful together only on acceptance. A declined or failed
 * call may leave one view populated; no owning allocation is transferred in any case.
 * @return One when both exact coordinates are available, zero if capacity is insufficient, or minus one on
 * integer-kernel failure. No rounding, ownership transfer, default or host-mode change occurs. Exact
 * cancellation produces positive zero; adding two signed zeros follows nearest-even scalar rules.
 * A zero-capacity call accepts source-preserving or cancelling pairs without scratch; other pairs decline.
 * Accepted views expire with their source/scratch storage; independent calls are reentrant.
 */
int numf_sum_exact_pair_views(const numf_view_t sources[4], bool subtract,
                               uint64_t *scratch, size_t capacity, numf_view_t result[2]);

/**
 * @brief Round exact words with a wide intermediate scale, checking range after final normalisation.
 * @param words Borrowed least-significant-first magnitude, unchanged; NULL allowed only for zero count.
 * @param count Readable word count, with leading zero words permitted.
 * @param scale Exact intermediate binary scale, before rounding and trailing-zero removal.
 * @param negative Result sign, retained even for zero.
 * @param precision Valid significant binary result precision.
 * @param tail Zero for ties to even; +1/-1 only with the same proved infinitesimal contract as numf_round_tail().
 * @return Independent owner released with numf_free(), or NULL with EINVAL/ENOMEM/EOVERFLOW.
 * Persistent exponents remain signed 64-bit. A wide intermediate does not reject a representable final value;
 * input words are never retained, scratch expires before return, and immutable calls are reentrant.
 */
numf_t *numf_round_scaled_words(const uint64_t *words, size_t count, __int128 scale,
                               bool negative, size_t precision, int tail);

/**
 * @brief Capture an already rounded canonical single-word result without repeating numerical rounding.
 * @param word Non-zero odd significand, proved to fit precision by the owning arithmetic kernel.
 * @param scale Exact binary scale after normalisation, checked against persistent exponent limits here.
 * @param negative Result sign.
 * @param precision Valid significant binary result precision, established before the kernel is called.
 * @return Independent owner released with numf_free(), or NULL with ENOMEM/EOVERFLOW.
 * This private entry shares owner allocation and cache selection, never retains input storage, and is
 * reentrant. Callers must settle every guard, sticky and tie decision before choosing this entry.
 */
numf_t *numf_capture_word(uint64_t word, __int128 scale, bool negative, size_t precision);

/**
 * @brief Round one exact native two-word magnitude and capture its canonical owner directly.
 * @param magnitude Exact unsigned magnitude, including zero, passed by value.
 * @param scale Exact intermediate binary scale, checked after rounding and normalisation.
 * @param negative Result sign, retained for zero.
 * @param precision Valid significant binary precision, established by the owning entry.
 * @param tail Zero for ties to even; +1/-1 only under the proved infinitesimal contract of numf_round_tail().
 * @return Independent owner released with numf_free(), or NULL with ENOMEM/EOVERFLOW.
 * Sources require no numerical owner or borrowed span. The kernel never rounds an operand before the
 * operation; all target guard, sticky and tie decisions happen here. Immutable calls are reentrant.
 */
numf_t *numf_round_pair(unsigned __int128 magnitude, __int128 scale, bool negative, size_t precision, int tail);

/**
 * @brief Round an exact two-word intermediate through the shared nearest-even finite rounding kernel.
 * @param magnitude Complete exact unsigned magnitude, including zero, passed by value and never retained.
 * @param scale Exact intermediate binary scale, checked after rounding and canonical normalisation.
 * @param negative Result sign, preserved for zero.
 * @param precision Valid positive significant binary result budget, established by the owning caller.
 * @return Independent owner released with numf_free(), or NULL with ENOMEM/EOVERFLOW.
 * Unlike an enclosure endpoint, this input has no infinitesimal tail. The six-argument entry avoids
 * stack argument traffic while sharing the same guard/sticky, lifetime and allocation rules. Source
 * values and the floating environment remain unchanged; independent calls are reentrant.
 */
numf_t *numf_round_exact_pair(unsigned __int128 magnitude, __int128 scale, bool negative, size_t precision);

/**
 * @brief Capture a complete already-rounded bounded result through shared canonical storage.
 * @param magnitude Unsigned rounded magnitude, including zero, passed by value and never retained.
 * @param scale Exact intermediate binary scale, checked after removing every trailing zero bit.
 * @param negative Result sign, retained for zero.
 * @param precision Valid significant binary result budget. After trailing-zero removal the magnitude
 * fits this budget; callers have already settled every discarded guard/sticky bit and rounding carry.
 * @return Independent owner released with numf_free(), or NULL with ENOMEM/EOVERFLOW.
 * This private constructor does not repeat a completed guard/sticky decision. Native general rounding
 * and already-rounded quotient/root results share its canonicalisation code. Allocation, cache selection
 * and temporary lifetime rules remain in the C owner; immutable independent calls are reentrant.
 */
numf_t *numf_capture_rounded_pair(unsigned __int128 magnitude, __int128 scale, bool negative, size_t precision);

/**
 * @brief Store a non-zero arithmetic result whose complete rounding decision is already settled.
 * @param words Borrowed least-significant-first rounded magnitude with a non-zero final word; unchanged.
 * @param count Positive readable word count, proved to fit the requested precision after canonicalisation.
 * @param scale Exact signed intermediate binary scale, checked after removing trailing zero bits.
 * @param negative Result sign, passed by value.
 * @param precision Valid significant-bit budget, established by the exact rounding caller.
 * @return Independent finite owner released with numf_free(), or NULL with ENOMEM/EOVERFLOW.
 * An overflowing rounding carry is allowed when canonicalisation restores the precision bound. No second
 * rounding, retained scratch, operand mutation or floating-mode change occurs; independent calls are reentrant.
 * This unchecked constructor is private to the finite arithmetic implementation.
 */
numf_t *numf_capture_rounded_words(const uint64_t *words, size_t count, __int128 scale,
                                   bool negative, size_t precision);

/**
 * @brief Round a finite real cube root once using an exact guarded integer-root enclosure.
 * @param value Borrowed finite input, unchanged; negative real values and signed zeros remain real.
 * @param precision Supported non-zero significant-bit result budget.
 * @return Independent owner released with numf_free(), or NULL with EINVAL/ENOMEM/EOVERFLOW.
 * Guard bits and a proved prefix interval settle ordinary results without computing irrelevant exact
 * digits. Ambiguous intervals retain an exact root and remainder, including source truncation at halfway
 * boundaries. Integer search seeds never decide the answer; input and hardware rounding mode remain unchanged.
 * No borrowed scratch escapes, and independent calls are reentrant. Principal complex promotion belongs
 * to the containing real/complex dispatch rather than this real magnitude kernel.
 */
numf_t *numf_cube_root_work(const numf_t *value, size_t precision);

/**
 * @brief Try a precision-growing positive dyadic root with an explicit Newton curvature enclosure.
 * @param source Borrowed non-zero positive canonical dyadic view, unchanged and never retained.
 * @param degree Root order from four through one hundred.
 * @param precision Valid significant result bits; rounding is to nearest with ties to even.
 * @param[out] result Required destination changed only on acceptance; release the escaped owner with numf_free().
 * @return One on proved final rounding, zero for an ambiguous interval or unconverged seed so the exact
 * root kernel can take over, or minus one with EINVAL/ENOMEM/EOVERFLOW on failure. The original source
 * is recaptured for each precision step. The binary64 seed never determines acceptance. No scratch
 * escapes, no default or host mode changes occur, and independent immutable calls are reentrant.
 */
int numf_root_refine_view(const numf_view_t *source, unsigned long degree, size_t precision, numf_t **result);

/**
 * @brief Try a positive exact-ratio root using original-source capture and a Newton error enclosure.
 * @param numerator Borrowed live exact integer, unchanged and never retained.
 * @param denominator Borrowed non-zero exact integer; signs must form a positive non-zero ratio.
 * @param degree Root order from four through one hundred.
 * @param precision Valid nearest-even significant result bits.
 * @param[out] result Required destination changed only on acceptance; release its owner with numf_free().
 * @return One for certified rounding, zero for ambiguity or failed convergence, or minus one with
 * EINVAL/EDOM/ENOMEM/EOVERFLOW on failure. Every working capture starts from the original exact ratio;
 * a coarse capture chooses only binary normalisation. Halfways retain the exact integer-root fallback.
 * No input, default or host mode is changed; ordinary finite workspaces and reentrant ownership apply.
 */
int numf_root_refine_fraction(number_t numerator, number_t denominator, unsigned long degree,
                              size_t precision, numf_t **result);

/**
 * @brief Divide two non-zero word significands and capture one correctly rounded finite result.
 * @param numerator Positive exact word numerator, passed by value.
 * @param denominator Positive exact word denominator, passed by value.
 * @param scale Exact binary exponent difference before quotient normalisation.
 * @param negative Result sign.
 * @param precision Valid significant binary precision from one through 128, established by the owning entry.
 * @return Independent owner released with numf_free(), or NULL with ENOMEM/EOVERFLOW.
 * The selected digit kernel settles quotient and remainder without numerical temporaries. Suitable
 * native extended hardware may round exactly represented integer inputs directly to a 64-bit result;
 * other hardware control settings retain integer division. Guard and tie decisions remain exact,
 * rounding and precision controls are preserved, no source storage is retained, and calls are reentrant.
 */
numf_t *numf_divide_word(uint64_t numerator, uint64_t denominator, __int128 scale, bool negative, size_t precision);

/**
 * @brief Evaluate the independent C word-division path for native differential verification.
 * @param numerator Positive exact word numerator, passed by value and unchanged.
 * @param denominator Positive exact word denominator, passed by value and unchanged.
 * @param scale Exact binary exponent difference before quotient normalisation.
 * @param negative Result sign.
 * @param precision Significant binary budget from 65 through 128, proved by the native caller.
 * @return Independent finite owner released with numf_free(), or NULL with ENOMEM/EOVERFLOW.
 * This native-backend reference retains the portable normalisation and scratch policy independently
 * of native register arithmetic. It retains no source or scratch, changes no floating environment, and is reentrant.
 */
numf_t *numf_divide_word_wide(uint64_t numerator, uint64_t denominator, __int128 scale,
                             bool negative, size_t precision);

/**
 * @brief Divide two bounded significands through the shared integer pair kernel and round once.
 * @param numerator Positive exact magnitude of at most two words, passed by value.
 * @param denominator Positive exact magnitude with a non-zero high word, passed by value.
 * @param scale Exact binary exponent difference before quotient normalisation.
 * @param negative Result sign.
 * @param precision Valid significant binary precision from one through 128, established before this call.
 * @return Independent owner released with numf_free(), or NULL with ENOMEM/EOVERFLOW.
 * Four significant numerator words and one writable shift-carry word suffice by the scaling bound.
 * No integer owner or operand rounding occurs; exact remainder comparison settles ties to even, and no
 * scratch escapes. Calls are reentrant.
 */
numf_t *numf_divide_pair(unsigned __int128 numerator, unsigned __int128 denominator, __int128 scale,
                        bool negative, size_t precision);

/**
 * @brief Round a normalised proper two-word quotient to an unsigned fixed-point integer.
 * @param numerator Unsigned magnitude strictly below denominator, including zero, passed by value.
 * @param denominator Unsigned magnitude with bit 127 set, passed by value and never modified.
 * @param precision Fractional-bit budget from 64 through 120, established by the owning entry.
 * @return Round-to-nearest-even of numerator*2^precision/denominator. The result may equal 2^precision.
 * A proved short-division enclosure handles ordinary rounding; ambiguous midpoints use an exact
 * four-word product. No allocation, failure, errno change, retained storage or floating operation occurs.
 * Only finite arithmetic implementation consumers may use this unchecked, reentrant kernel.
 */
unsigned __int128 numf_divide_fraction_pair(unsigned __int128 numerator, unsigned __int128 denominator,
                                            size_t precision);

/**
 * @brief Compare a proper two-word quotient with one exact fixed-point rounding midpoint.
 * @param numerator Unsigned magnitude below denominator, passed by value and never modified.
 * @param denominator Unsigned magnitude with bit 127 set, passed by value.
 * @param rounded Lower fixed-point integer candidate, with at most precision significant bits.
 * @param precision Fractional-bit budget from 64 through 120, established by the arithmetic caller.
 * @return true when the exact quotient rounds above rounded, including an odd exact midpoint tie;
 * false otherwise. The caller proves this is the only candidate midpoint. Four-word exact products
 * allocate and retain nothing, cannot fail, leave errno unchanged and are reentrant. This slow path
 * is shared by the complete native and portable finite quotient implementations.
 */
bool numf_divide_fraction_midpoint(unsigned __int128 numerator, unsigned __int128 denominator,
                                   unsigned __int128 rounded, size_t precision);

/**
 * @brief Compute both exact 128-bit fractional quotient and remainder of a normalised proper ratio.
 * @param numerator Unsigned magnitude below denominator, including zero, passed by value.
 * @param denominator Unsigned magnitude with bit 127 set, passed by value and never modified.
 * @param[out] remainder Required two writable words, initialised to the exact non-negative remainder.
 * @return floor(numerator*2^128/denominator). A bounded reciprocal approximation is corrected through
 * its exact residual; no precision is discarded. Validated inputs cannot fail, no allocation
 * or floating operation occurs, errno is unchanged and independent calls are reentrant. This unchecked
 * kernel belongs to finite arithmetic; public callers use the numerical facade.
 */
unsigned __int128 numf_divide_fraction_full(unsigned __int128 numerator, unsigned __int128 denominator,
                                            uint64_t remainder[2]);

/**
 * @brief Round an exact integer ratio times a separate binary power into one finite owner.
 * @param numerator Borrowed exact integer numerator, unchanged and never retained.
 * @param denominator Borrowed non-zero exact integer denominator, unchanged; its sign may cancel the numerator's.
 * @param scale Exact binary scale in a wide temporary, permitting cancellation before the final exponent check.
 * @param precision Valid significant binary result precision.
 * @return Independent owner released with numf_free(), or NULL with EINVAL/EDOM/ENOMEM/EOVERFLOW.
 * Only the final quotient is rounded. Zero becomes positive zero; all scratch expires before return and
 * immutable calls are reentrant. This is shared only within the finite floating implementation.
 */
numf_t *numf_from_scaled_fraction(number_t numerator, number_t denominator, __int128 scale, size_t precision);

/**
 * @brief Compute a finite square root through exact integer-word arithmetic after entry validation.
 * @param value Borrowed non-NULL finite owner, unchanged and never retained.
 * @param precision Valid significant binary precision, checked by the owning entry before this call.
 * @return Independent owner released with numf_free(), or NULL with EDOM/ENOMEM/EOVERFLOW.
 * Negative non-zero values are outside the real domain; either signed zero is preserved. Scratch never
 * escapes, all source bits participate in the final rounding decision, and immutable calls are reentrant.
 */
numf_t *numf_sqrt_words(const numf_t *value, size_t precision);

/**
 * @brief Round a prevalidated positive one/two-word owner using the shared sixteen-unit root enclosure.
 * @param value Borrowed materialised canonical finite owner, with one or two significant words; unchanged.
 * @param precision Significant binary result budget from65 through118, established by the owning caller.
 * @return Independent nearest-even finite owner released with numf_free(), or NULL with ENOMEM/EOVERFLOW.
 * This native same-module entry preserves incoming floating controls. Ambiguous midpoint enclosures use
 * numf_sqrt_words() with the complete original operand. Static assertions in numf.c guard private offsets;
 * no representation escapes the owning module, no source is retained and immutable calls are reentrant.
 */
numf_t *numf_sqrt_short_value(const numf_t *value, size_t precision);

/**
 * @brief Complete the principal owning root when the native short-owner admission does not apply.
 * @param value Borrowed live floating handle selected by concrete dispatch, unchanged and never retained.
 * @return Independent scoped result released with num_destroy(), or invalid with ENOMEM/EDOM/EOVERFLOW.
 * Inline inputs, named generations, exceptional values, negative real promotion and other precisions
 * preserve the ordinary root implementation. Signed zeros retain their sign and source precision.
 * This same-module native fallback is absent from portable builds; it changes no host controls,
 * releases all temporary storage before return and supports independent reentrant calls.
 */
number_t numf_square_root_fallback(number_t value);

/**
 * @brief Compute a real square root from an already validated and materialised finite view.
 * @param source Borrowed immutable canonical dyadic view, valid throughout this call and never retained.
 * @param precision Valid significant binary precision, checked by the owning entry before this call.
 * @return Independent owner released with numf_free(), or NULL with EDOM/ENOMEM/EOVERFLOW.
 * Negative non-zero values fail with EDOM; either signed zero is preserved. All source bits participate
 * in rounding. This module-private entry skips repeated owner validation; immutable calls are reentrant.
 */
numf_t *numf_sqrt_view(const numf_view_t *source, size_t precision);

/**
 * @brief Find the exact binary exponent of the ratio of two positive integer significands.
 * @param left Borrowed non-zero word view with a non-zero last word; unchanged and never retained.
 * @param right Borrowed non-zero word view with a non-zero last word; unchanged and never retained.
 * @return The unique exponent e satisfying 2^(e-1)<=left/right<2^e. Counts must already satisfy the
 * finite constructor's representable-size bounds. Ignores each view's sign, scale and precision.
 * No allocation or floating arithmetic occurs; validated inputs cannot fail and calls are reentrant.
 * Native and portable finite division share this same-module unchecked entry.
 */
int64_t numf_word_ratio_exponent(const numf_view_t *left, const numf_view_t *right);

/**
 * @brief Finish an exact quotient-exponent comparison after equal normalised leading words.
 * @param left Borrowed non-zero word view, unchanged and never retained.
 * @param right Borrowed non-zero word view, unchanged and never retained.
 * @param left_shift Leading-zero count of the left view's non-zero last word, from 0 through 63.
 * @param right_shift Leading-zero count of the right view's non-zero last word, from 0 through 63.
 * @param exponent Difference between the exact significant-bit lengths of left and right.
 * @return exponent or exponent+1 according to the complete remaining words, with equality selecting
 * exponent+1. The first normalised words must compare equal. Allocates nothing, cannot fail on the
 * validated inputs, changes no floating controls or errno, and immutable calls are reentrant.
 */
int64_t numf_word_ratio_tail(const numf_view_t *left, const numf_view_t *right,
                             unsigned left_shift, unsigned right_shift, int64_t exponent);

/**
 * @brief Round one validated floating owner to an integer without constructing its public handle.
 * @param source Borrowed live ordinary or named owner, unchanged and never retained.
 * @param operation Valid index: zero for floor, one for ceiling, two for exact halves away from zero.
 * @return Independent numf_free() owner, or NULL with ENOMEM/EOVERFLOW/ERANGE. Ordinary values retain
 * source precision, zero signs and non-finite classes. Named inputs become ordinary rounded snapshots.
 * Active workspaces retain their usual temporary lifetime; publication or explicit escape persists
 * results before that workspace closes. Defaults and host modes stay unchanged; immutable calls are reentrant.
 */
numf_t *numf_integral_value(const numf_t *source, unsigned operation);

/**
 * @brief Publish a uniquely owned ordinary integer-rounded float with exact presentation.
 * @param value Owning numf_integral_value() result or NULL, consumed even on publication failure.
 * @return Independent scoped num_destroy() owner, or invalid with the existing numerical error or
 * ENOMEM on scope-registration/escape failure. Source precision and classified signs remain unchanged.
 * Workspace escape and scope registration use the ordinary owning policies; no component alias is
 * retained. This same-module fallback also serves native wrappers; independent publication is reentrant.
 */
number_t numf_integral_publish(numf_t *value);
