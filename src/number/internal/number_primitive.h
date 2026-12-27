/**
 * @file number_primitive.h
 * @brief Declaration-only concrete primitive dispatch, coercion and overflow promotion.
 *
 * The numerical facade, primitive implementations and arbitrary-width bridge
 * share these declarations. Native union layout remains private to its source.
 * Public callers use number-t.h and never select concrete integer types.
 *
 * This interface is private to Number and its own verification clients. Other modules use
 * number-t.h or the controlled Number facades in src/internal/.
 *
 */
#pragma once
#if !defined(MARS_NUMBER_PRIMITIVE_INTERNAL_ACCESS) && \
    (!defined(__INTELLISENSE__) || !defined(__INCLUDE_LEVEL__) || __INCLUDE_LEVEL__ > 0)
#error "Define MARS_NUMBER_PRIMITIVE_INTERNAL_ACCESS immediately before this header"
#endif

#define MARS_NUMBER_DISPATCH_INTERNAL_ACCESS
#include "number_dispatch.h"

/**
 * @brief Test a validated primitive handle for exact zero without a second concrete dispatch.
 * @param value Required live canonical primitive handle, unchanged and never retained.
 * @return True when both native storage words are zero, false otherwise. The caller has already
 * established a primitive backend; heap, invalid or forged handles are outside this unchecked
 * helper's contract. Constructors and arithmetic clear unused native bits. No allocation, failure,
 * errno or default change occurs; immutable reads are reentrant.
 */
static inline bool num_primitive_is_zero(const number_t *value) {
    return value->storage[0] == 0 && value->storage[1] == 0;
}

/**
 * @brief Single immutable primitive dispatch table, indexed by kind minus NUMBER_U16.
 * Each dense row describes one concrete signed/unsigned width; named fields are operation columns.
 * Rows have static lifetime, contain no empty type slots and never expose the private native union.
 * The facade returns borrowed row addresses; callers must neither modify nor release them.
 */
extern const number_backend_t number_primitive_backends[NUMBER_I128 - NUMBER_U16 + 1];

/**
 * @brief Smallest unsigned concrete kinds indexed by an exact magnitude bit length from zero through 128.
 * The C selector and native construction entry share this immutable, process-lifetime table.
 * A signed result uses its signed bound's bit length plus one and the adjacent signed kind.
 * Callers must supply a valid index; no storage is owned, mutated or retained by reading the table.
 */
extern const number_kind_t number_primitive_widths[129];

/**
 * @brief Copy a primitive's exact magnitude with the selected concrete sign action.
 * @param number Borrowed valid primitive handle, unchanged and not consumed; heap integers are unsupported.
 * @param mode Reverse the source sign, force the positive magnitude or force the negative magnitude.
 * @return Independent canonical integer released with num_destroy(); zero stays unsigned zero.
 * Full-width unsigned negative results may allocate, returning invalid on allocation failure. Ordinary
 * temporary-scope registration applies; no input is retained and independent reads are reentrant.
 */
number_t num_primitive_with_sign(number_t number, number_sign_mode_t mode);

/**
 * @brief Canonical native payload masks indexed by concrete kind minus NUMBER_U16.
 * The eight masks retain only the selected width's bits, including narrow negative patterns.
 * Native and C constructors share this immutable, process-lifetime table; valid indices are required.
 * No caller owns or modifies the table, and independent reads are thread-safe.
 */
extern const unsigned __int128 number_primitive_masks[8];

/**
 * @brief Shift a validated unsigned primitive towards its most significant bit.
 * @param number Borrowed valid unsigned primitive, unchanged and not consumed.
 * @param bits Signed shift distance; negative distances perform an unsigned right shift.
 * @return Independent exact value released with num_destroy(), or invalid on allocation or size failure.
 * Primitive results require no allocation. Wide results retain the ordinary temporary-scope policy.
 * No borrowed storage is retained; independent calls may run concurrently.
 */
number_t num_primitive_unsigned_shift_left(number_t number, long bits);

/**
 * @brief Shift a validated unsigned primitive towards its least significant bit.
 * @param number Borrowed valid unsigned primitive, unchanged and not consumed.
 * @param bits Signed shift distance; negative distances select an exact left shift with overflow promotion.
 * @return Independent exact value released with num_destroy(), or invalid on allocation or size failure.
 * Primitive results require no allocation. Wide results retain the ordinary temporary-scope policy.
 * No borrowed storage is retained; independent calls may run concurrently.
 */
number_t num_primitive_unsigned_shift_right(number_t number, long bits);

/**
 * @brief Capture a signed native input in the smallest suitable primitive.
 * @param value Native value to capture exactly, without retaining storage.
 * @return Allocation-free owning value, released with num_destroy().
 */
number_t num_primitive_from_long(long value);

/**
 * @brief Parse an integer into native storage, promoting to arbitrary-width storage when required.
 * @param text Borrowed decimal input with the public constructor's syntax; never retained.
 * @return Independently owned value, or invalid for malformed input or allocation failure; release with num_destroy().
 */
number_t num_primitive_from_string(const char *text);

/**
 * @brief Select a primitive capable of storing an exact signed magnitude.
 * @param magnitude Exact unsigned magnitude.
 * @param negative Whether a non-zero result is negative.
 * @return Concrete primitive kind, or NUMBER_INTEGER when a heap magnitude is required.
 * No allocation or state mutation occurs.
 */
number_kind_t num_primitive_kind(unsigned __int128 magnitude, bool negative);

/**
 * @brief Construct a native value using a caller-validated concrete bit pattern.
 * @param kind Concrete primitive kind, or an unsupported identifier to reject.
 * @param bits Exact bit pattern proved representable for kind; narrowing is otherwise unsupported.
 * @return Allocation-free owned value, or invalid for an unsupported kind; release with num_destroy().
 */
number_t num_primitive_from_bits(number_kind_t kind, unsigned __int128 bits);

/**
 * @brief Select a concrete common type and return an independently owned arithmetic result.
 * @param left Borrowed valid or invalid integer handle, never consumed.
 * @param right Borrowed valid or invalid integer handle, never consumed.
 * @param operation Valid arithmetic selector.
 * @return Owned exact result, or invalid on input/allocation failure; release with num_destroy().
 */
number_t num_primitive_owned(const number_t *left, const number_t *right, number_integer_operation_t operation);

/**
 * @brief Dispatch an owning logical operation by concrete common type.
 * @param left Borrowed integer handle, never modified or retained.
 * @param right Borrowed integer handle, never modified or retained.
 * @param operation Valid logical-operation selector.
 * @return Owned exact result or invalid on input/allocation failure; release with num_destroy().
 */
number_t num_primitive_bitwise(const number_t *left, const number_t *right, number_bitwise_operation_t operation);

/**
 * @brief Construct a logical result directly from borrowed primitive or heap integer magnitudes.
 * @param left Borrowed valid integer; never consumed, modified or retained.
 * @param right Borrowed valid integer; may equal left.
 * @param operation Valid logical operation selector.
 * @return Independently owned exact result, or invalid on allocation/size failure; release with num_destroy().
 * No temporary numerical owners escape; independent values are thread-safe.
 */
number_t numz_bitwise_handles(const number_t *left, const number_t *right,
                               number_bitwise_operation_t operation);

/**
 * @brief Capture an already normalised magnitude in one independently owned integer allocation.
 * @param words Borrowed least-significant-first magnitude, NULL only for zero count; not retained.
 * @param count Significant word count; the last word must be non-zero when count is non-zero.
 * @param negative Requested sign of a non-zero result.
 * @return Owned heap integer, or invalid with errno set on allocation/size failure; release with num_destroy().
 * The constructor does not narrow its representation; public construction helpers select primitives first.
 * No caller storage is retained; independent calls are thread-safe and temporary scopes track the new owner.
 */
number_t numz_owned_words(const uint64_t *words, size_t count, bool negative);

/**
 * @brief Clone a heap integer through the shared independent magnitude constructor.
 * @param value Borrowed heap integer handle, not modified or consumed; a missing payload is permitted.
 * @return Independently owned heap integer, released with num_destroy(), or invalid for a missing payload
 * or allocation/size failure. Temporary scopes track the new owner; no caller storage is retained.
 * Independent immutable inputs can be used concurrently, with the usual thread-local scope lifetime.
 */
number_t numz_clone_owned(number_t value);

/**
 * @brief Preserve the complete scoped and oversized policy for a borrowed magnitude capture.
 * @param words Borrowed normalised magnitude containing count readable words, unchanged and not retained.
 * @param count Number of significant words; zero requires no readable words.
 * @param negative Requested sign of a non-zero magnitude; zero retains its canonical sign.
 * @return Independently owned integer, released with num_destroy(), or invalid on allocation/size failure.
 * Native captures use this fallback for active temporary scopes or unproved capacities. Scoped owners
 * follow normal automatic cleanup; immutable inputs may be shared across independent calls.
 */
number_t numz_owned_words_fallback(const uint64_t *words, size_t count, bool negative);

/**
 * @brief Capture a normalised negative two-word magnitude directly in its independent heap owner.
 * @param result Required uninitialised destination, receiving a live handle or an invalid handle on allocation failure.
 * @param low Least-significant magnitude word, captured by value.
 * @param high Non-zero most-significant magnitude word; this constructor does not narrow heap values.
 * @return result on every path. Release a live result with num_destroy(); temporary scopes track its owner.
 * No input buffer or destination address is retained. Independent calls are thread-safe.
 * The explicit destination and pointer return permit native owning entries to tail-call without a temporary handle.
 */
number_t *numz_owned_negative_pair(number_t *result, uint64_t low, uint64_t high);

/**
 * @brief Capture a negative two-word magnitude through the portable ownership and temporary-scope policy.
 * @param result Required uninitialised destination, receiving a live or invalid handle.
 * @param low Least-significant magnitude word, captured by value.
 * @param high Non-zero most-significant magnitude word; the result retains its heap representation.
 * @return result on every path; allocation failure produces an invalid handle. Release live values with num_destroy().
 * No input storage is retained. Native constructors use this entry when a temporary scope requires registration;
 * portable builds share numz_owned_negative_pair(). Independent calls are thread-safe.
 */
number_t *numz_owned_negative_pair_fallback(number_t *result, uint64_t low, uint64_t high);

/**
 * @brief Capture a normalised three-word magnitude directly in its independently owned final storage.
 * @param result Required uninitialised destination, receiving a live handle or invalid on allocation failure.
 * @param low Least-significant magnitude word, captured by value.
 * @param middle Middle magnitude word, captured by value.
 * @param high Non-zero most-significant magnitude word, captured by value.
 * @param negative Whether the stored non-zero magnitude is negative.
 * @return result on every path; release a live handle with num_destroy(). Temporary scopes track its owner.
 * No input buffer or destination address is retained; independent calls are thread-safe.
 * Native owning entries may tail-call this constructor without recalculating checked arithmetic.
 */
number_t *numz_owned_triple(number_t *result, uint64_t low, uint64_t middle, uint64_t high, bool negative);

/**
 * @brief Shift an integer using its arbitrary-width magnitude span implementation.
 * @param number Borrowed valid integer, never modified or retained.
 * @param distance Non-negative distance in bits.
 * @param left True for exact left shift, false for arithmetic right shift.
 * @return Owned exact result or invalid on allocation/range failure; release with num_destroy().
 */
number_t num_shift_span(number_t number, unsigned long distance, bool left);

/**
 * @brief Complement an exact integer when its representation has no dedicated complement method.
 * @param number Borrowed live integer, not consumed or retained; invalid input is propagated.
 * @return Independently owned exact complement, or an invalid handle on invalid input or allocation failure.
 * Release successful results with num_destroy(). Shared mutable operands require serialisation.
 */
number_t num_complement_span(number_t number);

/**
 * @brief Complement an unsigned primitive directly through its known magnitude representation.
 * @param number Borrowed live unsigned primitive; its input storage is never modified or retained.
 * @return Independently owned exact complement, or an invalid handle on allocation failure.
 * Release a successful result with num_destroy(). Overflow promotes through the existing integer
 * constructors and temporary scopes retain their normal ownership rules. Independent calls are thread-safe.
 */
number_t num_primitive_unsigned_complement(number_t number);

/**
 * @brief Apply the concrete pair coercion matrix and exact primitive operation.
 * @param left Borrowed valid integer input.
 * @param right Borrowed valid integer input.
 * @param result Borrowed live owning destination, allowed to alias either input; scratch policy is preserved.
 * @param operation Valid primitive operation selector.
 * @return True on success; false preserves the numerical destination on invalid input or allocation failure.
 */
bool num_primitive_binary(const number_t *left, const number_t *right, number_t *result,
                           number_integer_operation_t operation);

/**
 * @brief Promote an overflowing native operation through its concrete type table.
 * @param left Borrowed primitive input, not retained.
 * @param right Borrowed primitive input, not retained.
 * @param result Borrowed primitive destination, updated only after success.
 * @param operation Valid overflowing operation selector.
 * @return True on exact promotion, false preserves result on failure; overflow never wraps.
 */
bool num_primitive_promote(const number_t *left, const number_t *right, number_t *result,
                            number_integer_operation_t operation);

/**
 * @brief Materialise the owning result of a checked native overflow through the existing promotion table.
 * @param left Borrowed valid primitive input, not consumed or changed.
 * @param right Borrowed input of the same primitive representation.
 * @param operation ADD, SUBTRACT or MULTIPLY selector whose native result overflowed.
 * @return Independently owned promoted value, or invalid on allocation failure; release with num_destroy().
 * This cold path keeps temporary handle addresses out of ordinary native-return kernels.
 */
number_t num_primitive_promote_owned(const number_t *left, const number_t *right,
                                     number_integer_operation_t operation);

/**
 * @brief Divide using concrete coercion and checked signed-minimum promotion.
 * @param dividend Borrowed valid integer input.
 * @param divisor Borrowed integer input; zero is rejected without changing either result.
 * @param quotient Borrowed live owner, distinct from remainder; may alias an input.
 * @param remainder Borrowed live owner, distinct from quotient; may alias an input.
 * @return True on success; false preserves both numerical outputs on failure.
 */
bool num_primitive_divmod(const number_t *dividend, const number_t *divisor,
                           number_t *quotient, number_t *remainder);

/**
 * @brief Retain complete portable division validation for mixed native dispatch and portable builds.
 * @param dividend Borrowed valid or cleared input handle, or NULL; unchanged and not retained.
 * @param divisor Borrowed valid or cleared input handle, or NULL; numerical zero is rejected.
 * @param quotient Borrowed live destination, distinct from remainder; may alias an input.
 * @param remainder Borrowed live destination, distinct from quotient; may alias an input.
 * @return True on success; false preserves both numerical outputs for invalid handles, coincident destinations,
 * zero divisor or allocation failure. Destinations retain their ordinary storage policy and lifetime.
 * Independent immutable inputs may be shared across threads; writable destinations may not.
 */
bool num_primitive_divmod_fallback(const number_t *dividend, const number_t *divisor,
                                    number_t *quotient, number_t *remainder);

/**
 * @brief Compare integers through their concrete coercion matrix without allocation.
 * @param left Borrowed valid input.
 * @param right Borrowed valid input.
 * @return Exact signed order; invalid inputs return zero. No input state is retained.
 */
int num_primitive_compare(const number_t *left, const number_t *right);

/**
 * @brief Apply an exact arbitrary-width operation to borrowed primitive or heap integer views.
 * @param left Borrowed valid input, retained only for this call.
 * @param right Borrowed valid input, retained only for this call.
 * @param result Borrowed live destination; its arena and persistent capacity are retained when heap-backed.
 * @param operation Valid arithmetic selector.
 * @return True on success; false preserves result numerically on failure.
 */
bool numz_binary_handles(const number_t *left, const number_t *right, number_t *result,
                         number_integer_operation_t operation);

/**
 * @brief Divide borrowed integer views, preserving both outputs transactionally.
 * @param dividend Borrowed primitive or heap input.
 * @param divisor Borrowed primitive or heap input; zero is rejected transactionally.
 * @param quotient Borrowed live output, distinct from remainder; may alias an input.
 * @param remainder Borrowed live output; may alias an input.
 * @return True on success; false preserves both numerical outputs on failure.
 */
bool numz_divmod_handles(const number_t *dividend, const number_t *divisor,
                         number_t *quotient, number_t *remainder);

/**
 * @brief Compare primitive or heap integers using borrowed arbitrary-width views.
 * @param left Borrowed valid integer input.
 * @param right Borrowed valid integer input.
 * @return Exact order without allocation, mutation or retained input storage.
 */
int numz_compare_handles(const number_t *left, const number_t *right);

/**
 * @brief Copy an integer into an existing arbitrary-width owner without changing its arena.
 * @param source Borrowed valid input.
 * @param result Borrowed live heap-backed destination, allowed to alias source.
 * @return True on success; false preserves the numerical destination on allocation failure.
 */
bool numz_copy_handle(const number_t *source, number_t *result);

/**
 * @brief Import a magnitude into an existing arbitrary-width destination.
 * @param result Borrowed live heap owner.
 * @param words Borrowed normalised or zero-padded magnitude span, NULL only for zero count.
 * @param count Number of readable words.
 * @param negative Whether a non-zero result is negative.
 * @return True on success; false preserves numerical storage on invalid input or allocation failure.
 */
bool numz_import_words(number_t *result, const uint64_t *words, size_t count, bool negative);
