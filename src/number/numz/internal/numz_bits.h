/**
 * @file numz_bits.h
 * @brief Private owning methods and borrowed-span logical kernels for signed integers.
 *
 * The integer owner provides persistent output storage and normalised magnitude
 * spans. The span kernels never allocate, expose integer layouts or retain
 * storage. Concrete owning callbacks allocate independent results and preserve
 * ordinary numerical ownership and temporary scopes. Applications use the
 * logical functions in number-t.h.
 */
#pragma once
#if !defined(MARS_NUMZ_BITS_INTERNAL_ACCESS) && \
    (!defined(__INTELLISENSE__) || !defined(__INCLUDE_LEVEL__) || __INCLUDE_LEVEL__ > 0)
#error "Define MARS_NUMZ_BITS_INTERNAL_ACCESS immediately before this header"
#endif

#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>

#include "number-t.h"
#define MARS_NUMBER_DISPATCH_INTERNAL_ACCESS
#include "number_dispatch.h"

/**
 * @brief Form the exact infinite-two's-complement conjunction of two heap integers.
 * @param left Required borrowed valid heap-integer handle, unchanged and not retained.
 * @param right Required borrowed valid heap-integer handle; may equal left and is not retained.
 * @return Independent owned result released with num_destroy(), or invalid on allocation or size failure.
 * Narrow results retain primitive compaction; signed inputs and temporary scopes share the portable policy.
 * Immutable inputs may be borrowed by independent concurrent calls.
 */
number_t numz_and_owned(const number_t *left, const number_t *right);

/**
 * @brief Form the exact infinite-two's-complement inclusive disjunction of two heap integers.
 * @param left Required borrowed valid heap-integer handle, unchanged and not retained.
 * @param right Required borrowed valid heap-integer handle; may equal left and is not retained.
 * @return Independent owned result released with num_destroy(), or invalid on allocation or size failure.
 * Narrow results retain primitive compaction; signed inputs and temporary scopes share the portable policy.
 * Immutable inputs may be borrowed by independent concurrent calls.
 */
number_t numz_or_owned(const number_t *left, const number_t *right);

/**
 * @brief Form the exact infinite-two's-complement exclusive disjunction of two heap integers.
 * @param left Required borrowed valid heap-integer handle, unchanged and not retained.
 * @param right Required borrowed valid heap-integer handle; may equal left and is not retained.
 * @return Independent owned result released with num_destroy(), or invalid on allocation or size failure.
 * Leading cancellations preserve narrow compaction; signed inputs and scopes share the portable policy.
 * Immutable inputs may be borrowed by independent concurrent calls.
 */
number_t numz_xor_owned(const number_t *left, const number_t *right);

/**
 * @brief Apply a sign-specific logical identity to two known heap integers.
 * @param left Required borrowed live heap integer; unchanged and not retained.
 * @param right Required borrowed live heap integer, allowed to equal left; unchanged and not retained.
 * @param operation Valid AND, OR or XOR selector; at least one operand must be negative.
 * @return Independent exact result released with num_destroy(), or invalid on allocation/size failure.
 * Proved bounded prefixes select their dense word method once; other shapes use the general signed policy.
 * Temporary scopes and primitive compaction remain supported; immutable inputs may be shared concurrently.
 */
number_t numz_bitwise_signed_handles(const number_t *left, const number_t *right,
                                      number_bitwise_operation_t operation);

/**
 * @brief Enter native mixed logical arithmetic after the parent has proved both concrete integer kinds.
 * @param left Required borrowed original first handle, unchanged and never retained.
 * @param right Required borrowed original second handle, unchanged and never retained.
 * @param operation Valid AND, OR or XOR selector.
 * @param heap The original left or right handle whose backend is the heap integer backend.
 * @param primitive The other original handle, proved to use one of the eight registered primitive integer rows.
 * @return Independently owned exact result, released with num_destroy(), or invalid on size/allocation failure.
 * The parent dispatcher supplies the kind proof and canonical orientation; this native-only entry shares the
 * ordinary bounded, scoped and borrowing policies without checking those kinds twice. Inputs remain immutable
 * and may be borrowed concurrently; no descriptor or caller address is retained.
 */
number_t numz_bitwise_mixed_handles(const number_t *left, const number_t *right,
                                     number_bitwise_operation_t operation, const number_t *heap,
                                     const number_t *primitive);

/**
 * @brief Apply the complete portable borrowing policy behind native mixed logical dispatch.
 * @param left Borrowed valid primitive or heap integer, unchanged and never retained.
 * @param right Borrowed valid primitive or heap integer; may equal left and is not retained.
 * @param operation Valid AND, OR or XOR column.
 * @return Independent exact owned result, released with num_destroy(), or invalid on size/allocation failure.
 * Temporary scopes are preserved. The native entry handles proved bounded results before using this fallback;
 * neither entry exposes borrowed stack descriptors to callers. Immutable inputs may be shared concurrently.
 */
number_t numz_bitwise_handles_fallback(const number_t *left, const number_t *right,
                                        number_bitwise_operation_t operation);

/**
 * @brief Form a sign-specific logical magnitude from arbitrary normalised input widths.
 * @param output Disjoint writable result satisfying the selected method's documented capacity, never retained.
 * @param left Borrowed first magnitude; positive for mixed-sign methods, negative otherwise.
 * @param na Significant first magnitude words; zero is permitted for a positive operand.
 * @param right Borrowed negative second magnitude, non-empty and unchanged; may equal left.
 * @param nb Significant second magnitude words; inputs need only their significant readable spans.
 * @return Normalised result length; the owning plan supplies its sign. No allocation or failure occurs.
 * Separate result spans permit concurrent calls; zero has no sign regardless of the selected plan.
 */
typedef size_t (*numz_signed_bit_method_t)(uint64_t *output, const uint64_t *left, size_t na,
                                          const uint64_t *right, size_t nb);

/** @brief Capacity-selector slots shared by logical plans and the owning result-reservation table. */
enum {
    NUMZ_BIT_WIDTH_MAXIMUM, /**< The longer input; optional high carry is specified separately. */
    NUMZ_BIT_WIDTH_LEFT,    /**< The first input's width. */
    NUMZ_BIT_WIDTH_RIGHT,   /**< The second input's width. */
    NUMZ_BIT_WIDTH_MINIMUM  /**< The shorter input's width. */
};

/** @brief Private sign-specific logical plan shared by native and portable owning methods. */
typedef struct {
    numz_signed_bit_method_t method; /**< Borrowed-span kernel; never allocates or retains its arguments. */
    int sign;                      /**< Non-zero result sign, ignored for an empty magnitude. */
    bool extra;                    /**< Reserve an additional word for a possible high carry. */
    bool reverse;                  /**< Exchange magnitudes so the positive input precedes the negative input. */
    unsigned char width;           /**< NUMZ_BIT_WIDTH_* slot in the owning result-reservation table. */
    numz_signed_bit_method_t general; /**< Sparse and unequal-width method with the same sign and input order. */
} numz_dense_bit_plan_t;

/**
 * @brief Immutable logical plans indexed by operation and negative-input mask minus one.
 * The mask is one for a negative left operand and two for a negative right operand. Both inputs
 * must obey method's documented width bounds and have non-zero low negative words; general accepts
 * arbitrary normalised spans. The owner preserves the plan's capacity, sign and input order; nothing is retained.
 */
extern const numz_dense_bit_plan_t numz_dense_bit_plans[NUMBER_BITWISE_COUNT][3];

/**
 * @brief Form the and mixed logical magnitude for arbitrary input widths.
 * @param output Disjoint writable na-word result; never retained.
 * @param left Borrowed first magnitude, positive for mixed signs and negative otherwise; unchanged.
 * @param na Significant first magnitude words; may be zero only for a positive operand.
 * @param right Borrowed non-empty negative magnitude, unchanged and allowed to equal left.
 * @param nb Significant second magnitude words; inputs need only their significant readable words.
 * @return Normalised result length with its sign supplied by the owning plan; no allocation or failure.
 * Independent outputs are thread-safe. Applications use the public number logical API.
 */
size_t numz_bitwise_signed_and_mixed(uint64_t *output, const uint64_t *left, size_t na,
                                     const uint64_t *right, size_t nb);

/**
 * @brief Form the and negative logical magnitude for arbitrary input widths.
 * @param output Disjoint writable max(na,nb)+1-word result; never retained.
 * @param left Borrowed first magnitude, positive for mixed signs and negative otherwise; unchanged.
 * @param na Significant first magnitude words; may be zero only for a positive operand.
 * @param right Borrowed non-empty negative magnitude, unchanged and allowed to equal left.
 * @param nb Significant second magnitude words; inputs need only their significant readable words.
 * @return Normalised result length with its sign supplied by the owning plan; no allocation or failure.
 * Independent outputs are thread-safe. Applications use the public number logical API.
 */
size_t numz_bitwise_signed_and_negative(uint64_t *output, const uint64_t *left, size_t na,
                                     const uint64_t *right, size_t nb);

/**
 * @brief Form the or mixed logical magnitude for arbitrary input widths.
 * @param output Disjoint writable nb-word result; never retained.
 * @param left Borrowed first magnitude, positive for mixed signs and negative otherwise; unchanged.
 * @param na Significant first magnitude words; may be zero only for a positive operand.
 * @param right Borrowed non-empty negative magnitude, unchanged and allowed to equal left.
 * @param nb Significant second magnitude words; inputs need only their significant readable words.
 * @return Normalised result length with its sign supplied by the owning plan; no allocation or failure.
 * Independent outputs are thread-safe. Applications use the public number logical API.
 */
size_t numz_bitwise_signed_or_mixed(uint64_t *output, const uint64_t *left, size_t na,
                                     const uint64_t *right, size_t nb);

/**
 * @brief Form the or negative logical magnitude for arbitrary input widths.
 * @param output Disjoint writable min(na,nb)-word result; never retained.
 * @param left Borrowed first magnitude, positive for mixed signs and negative otherwise; unchanged.
 * @param na Significant first magnitude words; may be zero only for a positive operand.
 * @param right Borrowed non-empty negative magnitude, unchanged and allowed to equal left.
 * @param nb Significant second magnitude words; inputs need only their significant readable words.
 * @return Normalised result length with its sign supplied by the owning plan; no allocation or failure.
 * Independent outputs are thread-safe. Applications use the public number logical API.
 */
size_t numz_bitwise_signed_or_negative(uint64_t *output, const uint64_t *left, size_t na,
                                     const uint64_t *right, size_t nb);

/**
 * @brief Form the xor mixed logical magnitude for arbitrary input widths.
 * @param output Disjoint writable max(na,nb)+1-word result; never retained.
 * @param left Borrowed first magnitude, positive for mixed signs and negative otherwise; unchanged.
 * @param na Significant first magnitude words; may be zero only for a positive operand.
 * @param right Borrowed non-empty negative magnitude, unchanged and allowed to equal left.
 * @param nb Significant second magnitude words; inputs need only their significant readable words.
 * @return Normalised result length with its sign supplied by the owning plan; no allocation or failure.
 * Independent outputs are thread-safe. Applications use the public number logical API.
 */
size_t numz_bitwise_signed_xor_mixed(uint64_t *output, const uint64_t *left, size_t na,
                                     const uint64_t *right, size_t nb);

/**
 * @brief Form positive AND negative directly as a non-negative magnitude.
 * @param output Disjoint writable count-word result.
 * @param positive Borrowed positive magnitude prefix, unchanged.
 * @param negative Borrowed negative magnitude prefix with a non-zero low word.
 * @param count Positive first-prefix length; inputs may share storage and remain unchanged.
 * @param right_count Readable negative magnitude words, at least count; higher negative digits cannot contribute.
 * @return Significant words; no allocation, failure or retained storage. Independent outputs are thread-safe.
 */
size_t numz_bitwise_dense_and_mixed(uint64_t *output, const uint64_t *positive, size_t count,
                                    const uint64_t *negative, size_t right_count);

/**
 * @brief Form positive OR negative directly as a negative result magnitude.
 * @param output Disjoint writable right_count-word result.
 * @param positive Borrowed positive magnitude prefix, unchanged.
 * @param negative Borrowed negative magnitude prefix with a non-zero low word.
 * @param count Readable positive words, at least right_count; higher positive digits cannot contribute.
 * @param right_count Positive second-prefix length; inputs remain unchanged and may share storage.
 * @return Significant words; no allocation, failure or retained storage. Independent outputs are thread-safe.
 */
size_t numz_bitwise_dense_or_mixed(uint64_t *output, const uint64_t *positive, size_t count,
                                    const uint64_t *negative, size_t right_count);

/**
 * @brief Complement a validated heap integer through its concrete owning method.
 * @param number Borrowed live heap integer, unchanged and not consumed.
 * @return Independent exact infinite-two's-complement result, released with num_destroy(), or invalid on
 * allocation/size failure. Ordinary temporary-scope ownership applies; immutable inputs may be shared.
 */
number_t numz_complement_value(number_t number);

/**
 * @brief Retain portable complement, narrow-result compaction and scoped lifetime behaviour.
 * @param number Borrowed live heap integer, unchanged and not consumed.
 * @return Independent exact result, released with num_destroy(), or invalid on allocation/size failure.
 * This is the uncommon native fallback as well as the portable implementation; immutable inputs may be shared.
 */
number_t numz_complement_fallback(number_t number);

/**
 * @brief Retain complete bit-update borrowing, compaction and temporary-scope behaviour.
 * @param number Borrowed valid primitive or heap integer, unchanged and never retained.
 * @param bit_index Non-negative bit position in the infinite two's-complement sequence.
 * @param set True sets the bit and false clears it, including negative sign-extension bits.
 * @return Independently owned exact result released with num_destroy(), or invalid for invalid input,
 * allocation failure or an unaddressable result. Unchanged values are independently cloned.
 * Native callbacks handle proved positive wide results before entering this fallback. No input or
 * descriptor address escapes; ordinary temporary-scope rules apply to independent concurrent calls.
 */
number_t numz_change_bit_fallback(number_t number, size_t bit_index, bool set);

#if defined(MARS_NUMZ_BITS_VALUE_NATIVE)
/**
 * @brief Complete a native toggle's cold path with the shared compaction and storage policy.
 * @param number Borrowed valid integer, unchanged and not retained; invalid input returns invalid.
 * @param bit_index Non-negative position in the infinite two's-complement sequence.
 * @return Independent exact result released with num_destroy(), or invalid on allocation or size failure.
 * Primitive patterns are decoded once; narrowing, extension and temporary scopes retain ordinary ownership.
 * Independent immutable borrows may be processed concurrently.
 */
number_t numz_toggle_bit_fallback(number_t number, size_t bit_index);
#endif

/**
 * @brief Apply complete bit-update semantics after the caller has proved the heap-integer representation.
 * @param number Required borrowed valid heap-integer handle; unchanged and never retained.
 * @param bit_index Non-negative bit position in the infinite two's-complement sequence.
 * @param set True sets the bit and false clears it, including negative sign-extension bits.
 * @return Independently owned exact result released with num_destroy(), or invalid on allocation/size failure.
 * This entry avoids constructing a primitive magnitude view. Narrow results, unchanged values and temporary
 * scopes retain the shared policy; independent immutable input borrows may be used concurrently.
 */
number_t numz_change_bit_heap_owned(number_t number, size_t bit_index, bool set);

/**
 * @brief Compute a positive logical result directly in caller-owned, disjoint storage.
 * @param output Writable storage: min(na,nb) words for AND, max(na,nb) for OR/XOR; NULL for an empty result span.
 * @param left Borrowed least-significant-first magnitude; NULL only when na is zero.
 * @param na Available first-input words; AND/XOR permit leading zero words, while OR requires normalisation.
 * @param right Borrowed second magnitude; NULL only when nb is zero; may equal left.
 * @param nb Available second-input words, with the same normalisation policy as na.
 * @return Significant result words. No allocation, retained storage or failure path exists for valid spans.
 * Inputs remain unchanged; independent output spans permit concurrent calls.
 */
typedef size_t (*numz_positive_bit_method_t)(uint64_t *output, const uint64_t *left, size_t na,
                                            const uint64_t *right, size_t nb);

/**
 * @brief Positive logical dispatch distinguishes arbitrary spans from a proved exact equal width.
 * Both callbacks borrow immutable inputs and disjoint output only for their call. The equal-width
 * callback requires na == nb and a non-zero highest result word, or zero count with no readable words.
 * It returns that known count without normalising again; no allocation or failure occurs.
 */
typedef struct {
    /** @brief General callback retaining independent input lengths and result normalisation. */
    numz_positive_bit_method_t general;
    /** @brief Equal-width callback requiring the owner to have proved the exact output length already. */
    numz_positive_bit_method_t equal_known;
} numz_positive_bit_dispatch_t;

/**
 * @brief Immutable positive logical rows indexed by a valid NUMBER_BITWISE selector.
 * The owner and span dispatcher share these rows. Rows and function addresses have process lifetime;
 * callers neither own nor modify them, and concurrent read-only access is safe.
 */
extern const numz_positive_bit_dispatch_t numz_positive_bit_methods[NUMBER_BITWISE_COUNT];

/**
 * @brief Fill an equal-width conjunction whose exact output length is already proved.
 * @param output Disjoint writable na-word result, not retained; NULL is permitted for zero count.
 * @param left Borrowed first na-word magnitude, unchanged; NULL only for zero count.
 * @param na Common readable word count and exact significant output length.
 * @param right Borrowed second magnitude, allowed to equal left; NULL only for zero count.
 * @param nb Must equal na; a non-empty result must have a non-zero highest word.
 * @return na, without allocation, failure or repeated normalisation. Independent outputs are reentrant.
 * The native owner supplies the width proof; this callback is absent from portable dispatch rows.
 */
size_t numz_bitwise_positive_and_known(uint64_t *output, const uint64_t *left, size_t na,
                                       const uint64_t *right, size_t nb);

/**
 * @brief Fill an equal-width inclusive disjunction with its already proved significant width.
 * @param output Disjoint writable na-word result, not retained; NULL is permitted for zero count.
 * @param left Borrowed first na-word magnitude, unchanged; NULL only for zero count.
 * @param na Common readable word count and exact significant output length.
 * @param right Borrowed second magnitude, allowed to equal left; NULL only for zero count.
 * @param nb Must equal na; a non-empty result must have a non-zero highest word.
 * @return na, without allocation or failure. Independent outputs are reentrant.
 * The native owner supplies the width proof; portable dispatch retains the general callback.
 */
size_t numz_bitwise_positive_or_known(uint64_t *output, const uint64_t *left, size_t na,
                                      const uint64_t *right, size_t nb);

/**
 * @brief Fill an equal-width exclusive disjunction with its already proved significant width.
 * @param output Disjoint writable na-word result, not retained; NULL is permitted for zero count.
 * @param left Borrowed first na-word magnitude, unchanged; NULL only for zero count.
 * @param na Common readable word count and exact significant output length.
 * @param right Borrowed second magnitude, allowed to equal left; NULL only for zero count.
 * @param nb Must equal na; a non-empty result must have a non-zero highest word.
 * @return na, without allocation, failure or repeated normalisation. Independent outputs are reentrant.
 * The native owner supplies the width proof; this callback is absent from portable dispatch rows.
 */
size_t numz_bitwise_positive_xor_known(uint64_t *output, const uint64_t *left, size_t na,
                                       const uint64_t *right, size_t nb);

/**
 * @brief Write the exact conjunction of two non-negative magnitudes.
 * @param output Writable min(na,nb)-word span disjoint from inputs; NULL is permitted for an empty span.
 * @param left Borrowed least-significant-first first magnitude; NULL only for zero na.
 * @param na Available first-input words; leading zeros are permitted.
 * @param right Borrowed second magnitude; NULL only for zero nb, and may equal left.
 * @param nb Available second-input words; leading zeros are permitted.
 * @return Significant output words. No allocation, failure or retained storage; independent outputs are thread-safe.
 */
size_t numz_bitwise_positive_and(uint64_t *output, const uint64_t *left, size_t na,
                                 const uint64_t *right, size_t nb);

/**
 * @brief Write the exact inclusive disjunction of two non-negative magnitudes.
 * @param output Writable max(na,nb)-word span disjoint from inputs; NULL is permitted for an empty span.
 * @param left Borrowed normalised least-significant-first first magnitude; NULL only for zero na.
 * @param na Significant first-input words.
 * @param right Borrowed normalised second magnitude; NULL only for zero nb, and may equal left.
 * @param nb Significant second-input words.
 * @return Significant output words, always max(na,nb). No allocation, failure or retained storage;
 * independent disjoint outputs may be computed concurrently.
 */
size_t numz_bitwise_positive_or(uint64_t *output, const uint64_t *left, size_t na,
                                const uint64_t *right, size_t nb);

/**
 * @brief Write the exact exclusive disjunction of two non-negative magnitudes.
 * @param output Writable max(na,nb)-word span disjoint from inputs; NULL is permitted for an empty span.
 * @param left Borrowed least-significant-first first magnitude; NULL only for zero na.
 * @param na Available first-input words; leading zeros are permitted.
 * @param right Borrowed second magnitude; NULL only for zero nb, and may equal left.
 * @param nb Available second-input words; leading zeros are permitted.
 * @return Significant output words after leading cancellations. No allocation, failure or retained storage;
 * independent disjoint outputs may be computed concurrently.
 */
size_t numz_bitwise_positive_xor(uint64_t *output, const uint64_t *left, size_t na,
                                 const uint64_t *right, size_t nb);

/**
 * @brief Dispatch an exact logical operation on non-negative borrowed magnitudes.
 * @param output Writable storage disjoint from both inputs; AND needs min(na,nb) words, OR/XOR need max(na,nb).
 * @param left Borrowed least-significant-first normalised first magnitude; NULL only for zero na.
 * @param na Significant first-input words.
 * @param right Borrowed normalised second magnitude; NULL only for zero nb, and may equal left.
 * @param nb Significant second-input words.
 * @param operation Valid logical-operation selector.
 * @return Significant non-negative output words; no allocation, retained storage or failure path exists.
 * Zero-sized output permits NULL output. Independent disjoint results may be computed concurrently.
 */
size_t numz_bitwise_positive(uint64_t *output, const uint64_t *left, size_t na,
                              const uint64_t *right, size_t nb, number_bitwise_operation_t operation);
