/**
 * @file numz_shift.h
 * @brief Private bounded shift kernels and concrete owning callbacks.
 *
 * The selected native or portable backend consumes borrowed least-significant-first
 * words and writes only the supplied output span, without allocation. Concrete
 * callbacks preserve ordinary result ownership and temporary scopes. No integer
 * layout or persistent state is exposed. Applications use number-t.h instead.
 */
#pragma once
#if !defined(MARS_NUMZ_SHIFT_INTERNAL_ACCESS) && \
    (!defined(__INTELLISENSE__) || !defined(__INCLUDE_LEVEL__) || __INCLUDE_LEVEL__ > 0)
#error "Define MARS_NUMZ_SHIFT_INTERNAL_ACCESS immediately before this header"
#endif

#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>

#include "number-t.h"

/**
 * @brief Execute the concrete heap-integer left-shift callback without changing its borrowed input.
 * @param number Live heap integer, validated by the concrete backend dispatch; not consumed.
 * @param bits Signed distance; a negative value selects a floor-rounded right shift.
 * @return Independently owned exact result, released with num_destroy(), or an invalid handle on size/allocation failure.
 * Ordinary temporary-scope ownership applies. No shared input may be mutated concurrently.
 */
number_t numz_shift_left_value(number_t number, long bits);

/**
 * @brief Execute the concrete heap-integer floor-rounded right-shift callback.
 * @param number Live heap integer, validated by concrete dispatch; borrowed and unchanged.
 * @param bits Signed distance; a negative value selects a left shift.
 * @return Independent exact result, released with num_destroy(), or an invalid handle on size/allocation failure.
 * Ordinary temporary-scope ownership applies. Concurrent calls may borrow immutable inputs.
 */
number_t numz_shift_right_value(number_t number, long bits);

/**
 * @brief Retain the complete portable left-shift callback for uncommon native cases.
 * @param number Borrowed live heap integer, unchanged and not consumed.
 * @param bits Signed left-shift distance; negative distances select a right shift.
 * @return Independent exact result, released with num_destroy(), or invalid on size/allocation failure.
 * Handles scoped ownership and every signed/primitive boundary; immutable inputs may be shared.
 */
number_t numz_shift_left_fallback(number_t number, long bits);

/**
 * @brief Retain complete signed right-shift and scoped-ownership behaviour for native fallbacks.
 * @param number Borrowed live heap integer, unchanged and not consumed.
 * @param bits Signed right-shift distance; negative distances select a left shift.
 * @return Independent exact result released with num_destroy(), or invalid on size/allocation failure.
 * Floor rounding and ordinary temporary-scope lifetimes apply. Immutable inputs may be shared.
 */
number_t numz_shift_right_fallback(number_t number, long bits);

/**
 * @brief Retain scoped ownership and size failures for a promoted primitive left shift.
 * @param magnitude Borrowed-by-value non-zero native magnitude.
 * @param distance Unsigned shift distance, proved to produce more than 128 significant bits.
 * @param negative Whether the exact result is negative.
 * @return Independent exact integer, released with num_destroy(), or invalid on allocation/size failure.
 * This native fallback retains the ordinary temporary-scope contract and no input storage.
 */
number_t numz_shift_promoted_fallback(unsigned __int128 magnitude, unsigned long distance, bool negative);

/**
 * @brief Shift a complete word span towards its most significant end.
 * @param[out] output Storage for exactly count words; may equal input or overlap at a higher word address.
 * @param[in] input Borrowed count words; disjoint storage is unchanged. Overlap at a lower output address is unsupported.
 * @param count Word count, with no normalisation requirement; zero permits NULL pointers.
 * @param bits Shift distance from one through 63, required even for an empty span.
 * @return High bits shifted out, right-aligned; zero for an empty span. No extra word is written.
 * No allocation or failure occurs for valid spans; independent calls are thread-safe.
 */
uint64_t numz_shift_left_words(uint64_t *output, const uint64_t *input, size_t count, unsigned bits);

/**
 * @brief Shift a complete word span left through the admitted native AVX2 entry.
 * @param[out] output Exactly count writable words; may equal input or overlap at a higher word address.
 * @param input Borrowed count readable words, unchanged for disjoint output; never retained.
 * @param count Word count, with zero permitting NULL spans and returning zero.
 * @param bits Shift distance from one through 63, including for an empty span.
 * @return High bits shifted out, right-aligned; no extra word is written. Short spans reuse the
 * baseline entry. Call only after CPU/OS vector admission. Lower-address overlap is unsupported;
 * no allocation, failure, errno or host-mode change occurs, and disjoint calls are reentrant.
 */
uint64_t numz_shift_left_words_avx2(uint64_t *output, const uint64_t *input, size_t count, unsigned bits);

/**
 * @brief Shift a complete word span towards its least significant end.
 * @param[out] output Storage for exactly count words; may equal input or overlap at a lower word address.
 * @param[in] input Borrowed count words; disjoint storage is unchanged. Overlap at a higher output address is unsupported.
 * @param count Word count, with no normalisation requirement; zero permits NULL pointers.
 * @param bits Shift distance from one through 63, required even for an empty span.
 * @return Low bits shifted out, left-aligned; zero for an empty span. No extra word is written.
 * No allocation or failure occurs for valid spans; independent calls are thread-safe.
 */
uint64_t numz_shift_right_words(uint64_t *output, const uint64_t *input, size_t count, unsigned bits);

/**
 * @brief Shift a borrowed word span right when the displaced low bits are not required.
 * @param[out] output Storage for exactly count words; may equal input or overlap at a lower word address.
 * @param[in] input Borrowed count words; disjoint storage is unchanged. Higher overlapping output is unsupported.
 * @param count Number of words, including leading zero words; zero permits NULL pointers.
 * @param bits Shift distance from one through 63, including for an empty span.
 * @return No value. Valid spans have no failure path, allocation or retained storage.
 * Shares the ordinary right-shift implementation while omitting its unused carry calculation where possible.
 * Independent disjoint outputs are thread-safe; callers retain ownership of both spans.
 */
void numz_shift_right_words_discard(uint64_t *output, const uint64_t *input, size_t count, unsigned bits);

/**
 * @brief Shift a bounded span with four-word AVX2 lanes after native CPU admission.
 * @param[out] output Exactly count writable words, disjoint from input or overlapping at an equal/lower address.
 * @param[in] input Exactly count readable borrowed words, unchanged for disjoint output and never retained.
 * @param count Word count; zero permits NULL spans. Short spans use the existing complete SSE2 kernel.
 * @param bits Right-shift distance from one through 63, including for an empty span.
 * @return Nothing. No allocation, validation, errno change or floating operation occurs. Only native
 * x86-64 archives define this entry; the caller must establish AVX2 and operating-system vector support.
 * No read crosses the input span and no write crosses the output. Upper vector lanes are cleared before
 * returning to scalar/SSE code. Independently owned spans are reentrant.
 */
void numz_shift_right_words_discard_avx2(uint64_t *output, const uint64_t *input, size_t count, unsigned bits);

/**
 * @brief Add a bounded shifted magnitude using the baseline x86-64 word kernel.
 * @param output Writable count-word output, disjoint from both borrowed inputs; never retained.
 * @param high Borrowed count-word magnitude shifted towards its most significant end; unchanged.
 * @param low Borrowed count-word unshifted magnitude; unchanged and allowed to equal high.
 * @param count Readable and writable word count; zero permits NULL pointers.
 * @param bits Left-shift distance from one through 63, required even for an empty span.
 * @return Complete displaced high word including addition carry, or zero for an empty span.
 * No allocation, failure, floating-mode change or retained storage occurs. Independent outputs are reentrant.
 * The native loader selects this baseline when BMI2 is unavailable; public callers use number-t.h.
 */
uint64_t numz_add_shifted_words_x86_64(uint64_t *output, const uint64_t *high, const uint64_t *low,
                                      size_t count, unsigned bits);

/**
 * @brief Add a bounded shifted magnitude using flag-preserving BMI2 scalar shifts.
 * @param output Writable count-word output, disjoint from both borrowed inputs; never retained.
 * @param high Borrowed count-word shifted magnitude; unchanged.
 * @param low Borrowed count-word unshifted magnitude; unchanged and allowed to equal high.
 * @param count Readable and writable word count; zero permits NULL pointers.
 * @param bits Left-shift distance from one through 63, including for an empty span.
 * @return Complete displaced high word and addition carry; zero for an empty span.
 * Only the native loader may select this entry after proving BMI2 availability. No allocation, failure,
 * retained storage or floating-mode change occurs; independent outputs are reentrant.
 */
uint64_t numz_add_shifted_words_bmi2(uint64_t *output, const uint64_t *high, const uint64_t *low,
                                    size_t count, unsigned bits);
