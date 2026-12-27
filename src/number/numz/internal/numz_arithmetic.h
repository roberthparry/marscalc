/**
 * @file numz_arithmetic.h
 * @brief Private owning arithmetic and reusable kernels after integer shape dispatch.
 *
 * The integer dispatch row selects direct owning sums, differences and products. Proved
 * wide native products share final-result construction with mixed integer inputs. Reusable
 * callbacks receive bounded signed combinations or short products after shape
 * selection. Payload layouts remain private to numz.c; native offsets are checked
 * there. Public callers use number-t.h, without concrete payload access.
 * General same/opposite-effective-sign entries preserve original operand order
 * through the complete growth fallback, with fast doubling and exact cancellation.
 */
#pragma once

#if !defined(MARS_NUMZ_ARITHMETIC_INTERNAL_ACCESS) && \
    (!defined(__INTELLISENSE__) || !defined(__INCLUDE_LEVEL__) || __INCLUDE_LEVEL__ > 0)
#error "Define MARS_NUMZ_ARITHMETIC_INTERNAL_ACCESS immediately before this header"
#endif

#include <stdbool.h>
#include <stddef.h>

#include "number-t.h"

/** @brief Opaque owning integer prefix, known only to the concrete Numz implementation and its native entries. */
typedef struct _numz_value_t numz_value_t;

/**
 * @brief Allocate an independent owner and separate writable digits at an allocation-class boundary.
 * @param capacity Required digit capacity, at least two; overflowing byte counts fail before allocation.
 * @return Fresh zero owner with separately owned digits, or NULL with EINVAL/ENOMEM/EOVERFLOW. The caller
 * sets the significant length and sign before publishing through the integer backend, whose ordinary
 * destructor releases both allocations. No scope registration or arena retention occurs here; native
 * callers must already have excluded an active scope. Independent calls are reentrant.
 */
numz_value_t *numz_value_new_split(unsigned capacity);

/**
 * @brief Release an owning concrete integer through the native lifecycle entry.
 * @param[in,out] value Owning non-immortal integer handle, or NULL; a live handle is cleared completely.
 * @return Nothing. Ordinary independent owners release live ownership, with bounded private reuse of
 * released raw storage; active scopes and associated arenas retain the shared fallback bookkeeping.
 * No allocation occurs and no live numerical value is retained. Scoped handles require their owning thread;
 * independent owners may be released
 * on another thread after exclusive ownership transfer. Repeated release of a cleared handle is harmless.
 */
void numz_destroy_owned(number_t *value);

/**
 * @brief Apply complete scope, arena and independent-digit cleanup to an owning integer.
 * @param[in,out] value Owned non-immortal integer handle, or NULL; release clears the handle completely.
 * @return Nothing. Private arenas and scopes release their ownership once; bounded private caches may
 * retain released raw storage but no live numerical value. No allocation is performed. The portable backend
 * and exceptional native paths share this implementation.
 * Scoped handles require their owning thread; unscoped owners permit exclusive cross-thread transfer.
 */
void numz_destroy_owned_fallback(number_t *value);

/**
 * @brief Copy a live concrete integer into compatible reusable storage.
 * @param result Required live integer handle, permitted to equal value; its scratch policy is retained.
 * @param value Required borrowed live integer handle of the same representation, never retained or modified.
 * @return true on success; false preserves the numerical destination on allocation or size failure.
 * Sufficient capacity needs no allocation. Native builds use this entry; independent values are reentrant,
 * while shared mutable values and arenas require serialisation.
 */
bool numz_copy_values(number_t *result, const number_t *value);

/**
 * @brief Apply the complete portable copy policy, including storage growth.
 * @param result Required live integer destination, permitted to equal value; its scratch association is retained.
 * @param value Required borrowed live integer of the same representation, not retained or modified.
 * @return true on success; false on allocation or size failure, preserving the numerical destination.
 * The portable row and native growth fallback share this implementation. Independent calls are reentrant;
 * access to shared mutable storage requires serialisation.
 */
bool numz_copy_values_fallback(number_t *result, const number_t *value);

/**
 * @brief Add proved same-effective-sign magnitudes through their reusable owner.
 * @param result Required writable integer payload, permitted to equal either input.
 * @param left Required borrowed normalised payload with at least four significant words.
 * @param right Required borrowed normalised payload with at least four significant words.
 * @param sign Effective non-zero result sign, minus one or one; it may differ from the original right sign.
 * @return true on success; false on allocation or size failure, preserving the numerical destination.
 * No input or descriptor is retained. Existing arena and scope associations remain unchanged;
 * independent values are reentrant, while shared mutation requires serialisation.
 */
bool numz_add_equal_signs_values(void *result, const void *left, const void *right, int sign);

/**
 * @brief Preserve the complete owner policy for portable sums and unproved native capacities.
 * @param result Required writable payload, permitted to equal either input.
 * @param left Required borrowed normalised payload with at least four significant words.
 * @param right Required borrowed normalised payload with at least four significant words.
 * @param sign Effective non-zero result sign, minus one or one, with inputs in their original order.
 * @return true on success; false for allocation or size failure, preserving the numerical destination.
 * Inputs are not retained. The original order preserves subtraction retry semantics when effective
 * signs differ from stored signs. Existing storage ownership and serialisation rules apply.
 */
bool numz_add_equal_signs_values_fallback(void *result, const void *left, const void *right, int sign);

/**
 * @brief Subtract magnitudes with different effective signs through their reusable owner.
 * @param result Required writable integer payload, permitted to equal either input.
 * @param left Required borrowed normalised payload with at least four significant words.
 * @param right Required borrowed normalised payload with at least four significant words.
 * @param right_sign Effective non-zero right sign, opposite the left's stored sign.
 * @return true on success; false on allocation or size failure, preserving the numerical destination.
 * Neither input is retained. Equal magnitudes cancel exactly. Existing storage ownership and
 * scope associations remain unchanged; independent values are reentrant, shared mutation is serialised.
 */
bool numz_add_different_signs_values(void *result, const void *left, const void *right, int right_sign);

/**
 * @brief Preserve the portable owner policy and complete native growth fallback for opposite effective signs.
 * @param result Required writable integer payload, permitted to equal either input.
 * @param left Required borrowed normalised payload with at least four significant words.
 * @param right Required borrowed normalised payload with at least four significant words.
 * @param right_sign Effective non-zero right sign, opposite the left's stored sign, with original input order.
 * @return true on success; false on allocation or size failure without changing the numerical destination.
 * Original input order retains addition/subtraction retry semantics. No input is retained;
 * existing ownership, temporary-scope and shared-mutation rules apply.
 */
bool numz_add_different_signs_values_fallback(void *result, const void *left, const void *right, int right_sign);

/**
 * @brief Inspect the concrete integer sign without materialising a magnitude.
 * @param value Borrowed live integer handle with a non-NULL owner; cleared handles never enter this callback.
 * @return Minus one, zero or one. No allocation, mutation, retained storage or failure occurs.
 * The dispatch row supplies this callback after validating the handle representation.
 * Independent reads of immutable values may run concurrently; mutation requires serialisation.
 */
int numz_sign_handle(const number_t *value);

/**
 * @brief Multiply two validated integer payloads into a reusable destination through concrete shape dispatch.
 * @param left Borrowed live private integer payload, not retained; may alias result or right.
 * @param right Borrowed live private integer payload, not retained; may alias result.
 * @param result Required live private destination; receives the exact signed product on success.
 * @return true on success; false on size/allocation failure, preserving the destination's numerical value.
 * Native short products share the word kernel; other shapes retain the portable growth and scratch policy.
 * No borrowed storage escapes. Immutable inputs may be shared; mutation requires external serialisation.
 */
bool numz_multiply_values(const void *left, const void *right, void *result);

/**
 * @brief Apply the complete multiplication policy when a native reusable fast path is unsuitable.
 * @param left Borrowed live private integer payload, not retained and permitted to alias result or right.
 * @param right Borrowed live private integer payload, not retained and permitted to alias result.
 * @param result Required live private destination, numerically unchanged on failure.
 * @return true for an exact signed product; false on allocation/size failure with ordinary error reporting.
 * Owns temporary scratch locally; no input storage is retained. Shared mutation requires serialisation.
 */
bool numz_multiply_values_fallback(const void *left, const void *right, void *result);

/**
 * @brief Add borrowed integers directly into an independently owned result.
 * @param left Valid integer handle, unchanged and not retained; a native operand may be borrowed by a mixed call.
 * @param right Valid integer handle, unchanged and not retained; may equal left.
 * @return Exact owned result released with num_destroy(), or invalid on size/allocation failure.
 * The owning integer row selects this entry. Scoped values retain ordinary automatic cleanup.
 * Independent calls may borrow immutable inputs concurrently; shared mutation needs external serialisation.
 */
number_t numz_add_owned(const number_t *left, const number_t *right);

/**
 * @brief Subtract borrowed integers directly into an independently owned result.
 * @param left Valid borrowed minuend, unchanged and never retained.
 * @param right Valid borrowed subtrahend, unchanged and permitted to equal left; mixed native input is supported.
 * @return Exact owned difference released with num_destroy(), or invalid on size/allocation failure.
 * Ordinary temporary ownership applies. Read-only inputs may be shared by independent calls.
 */
number_t numz_sub_owned(const number_t *left, const number_t *right);

/**
 * @brief Multiply borrowed integer handles directly into an independently owned result.
 * @param left Required valid exact integer handle, retained only during the call.
 * @param right Required valid exact integer handle, permitted to equal left; not retained.
 * @return Owned exact product released with num_destroy(), or invalid on allocation or capacity failure.
 * Bounded wide inputs use one final allocation. Mixed, scoped and larger inputs keep the shared policy;
 * no borrowed digits escape and independent calls may run concurrently.
 */
number_t numz_mul_owned(const number_t *left, const number_t *right);

/**
 * @brief Preserve portable addition, mixed representations and scoped ownership for the owning integer row.
 * @param left Valid borrowed integer, unchanged and not retained.
 * @param right Valid borrowed integer, unchanged and permitted to equal left.
 * @return Exact owned sum released with num_destroy(), or invalid on size/allocation failure.
 * No borrowed storage is retained; ordinary scope lifetimes and independent-call rules apply.
 */
number_t numz_add_owned_fallback(const number_t *left, const number_t *right);

/**
 * @brief Preserve portable subtraction, mixed representations and scoped ownership for the owning integer row.
 * @param left Valid borrowed minuend, unchanged and not retained.
 * @param right Valid borrowed subtrahend, unchanged and permitted to equal left.
 * @return Exact owned difference released with num_destroy(), or invalid on size/allocation failure.
 * No borrowed storage is retained; ordinary scope lifetimes and independent-call rules apply.
 */
number_t numz_sub_owned_fallback(const number_t *left, const number_t *right);

/**
 * @brief Apply portable owned multiplication, including mixed representations and active temporary scopes.
 * @param left Required borrowed valid integer handle, not changed or retained.
 * @param right Required borrowed valid integer handle, permitted to equal left; not changed or retained.
 * @return Independent exact product released with num_destroy(), or invalid on allocation or capacity failure.
 * Native code delegates unsupported fast cases here before mutation. Ordinary scope and threading rules apply.
 */
number_t numz_mul_owned_fallback(const number_t *left, const number_t *right);

/**
 * @brief Multiply borrowed integer handles using the established general conversion and scratch policy.
 * @param left Required borrowed valid integer handle, not changed or retained.
 * @param right Required borrowed valid integer handle, permitted to equal left; not changed or retained.
 * @return Independent exact product released with num_destroy(), or invalid on allocation or capacity failure.
 * Native owning dispatch reaches this path directly when bounded specialisation is inapplicable;
 * ordinary narrowing, temporary-scope registration and independent-call threading rules are preserved.
 */
number_t numz_mul_general_owned(const number_t *left, const number_t *right);

/**
 * @brief Transfer a newly completed private integer owner to its narrowest exact owning handle.
 * @param owner Complete private integer payload, consumed by this call; never NULL and not a borrowed view.
 * @return Valid owned result released with num_destroy(); no allocation or failure occurs.
 * A compact result releases the consumed owner; a wide result adopts it. Native callbacks use this after
 * publishing normalised magnitude, sign and capacity. The owning C implementation retains all scope bookkeeping.
 */
number_t numz_compact_owned(void *owner);

/**
 * @brief Combine at most two-word integer magnitudes using an already selected second sign.
 * @param result Live writable integer payload; may equal either input exactly.
 * @param left Borrowed live first integer payload with at most two significant words; not retained.
 * @param right Borrowed live second payload with at most two significant words; may equal left; not retained.
 * @param right_sign Effective second sign: its stored sign for addition, or its negation for subtraction.
 * @return true on success; false on allocation or size failure, preserving the previous numerical result.
 * At least one input must have two words. Borrowed views need only their significant readable words;
 * zero permits no readable digits. The output needs its normal owner's two reserved slots. Independent outputs permit
 * concurrent calls; callers must serialise shared mutation. No payload or view is retained.
 */
bool numz_add_pair_values(void *result, const void *left, const void *right, int right_sign);

/**
 * @brief Apply the complete portable policy for the same bounded signed combination, including growth.
 * @param result Live writable integer payload, allowed to equal either input exactly.
 * @param left Borrowed live first payload, at most two words; not retained.
 * @param right Borrowed live second payload, at most two words; may equal left and is not retained.
 * @param right_sign Stored second sign for addition, or its negation for subtraction.
 * @return true on success; false on allocation or size failure without changing the previous numerical output.
 * The selected native implementation calls this when its sufficient capacity check cannot prove space.
 * The complete capacity is checked here, so an existing huge allocation need not grow. All shape, view-lifetime,
 * readable-span and external serialisation requirements match numz_add_pair_values().
 */
bool numz_add_pair_values_fallback(void *result, const void *left, const void *right, int right_sign);

/**
 * @brief Combine two normalised three-word magnitudes with an effective second sign.
 * @param result Required live private destination, allowed to equal either input exactly.
 * @param left Borrowed live integer payload with exactly three significant readable words, not retained.
 * @param right Borrowed live integer payload with exactly three significant readable words, not retained.
 * @param right_sign Stored second sign for addition, or its negation for subtraction; minus one or one.
 * @return true on success; false on size/allocation failure, preserving the destination's numerical value.
 * Inputs are captured before aliased writes. The native method checks capacity before publishing; the
 * portable owner retains transactional growth. Independent outputs permit concurrent calls; shared mutation
 * requires external serialisation. No borrowed storage escapes.
 */
bool numz_add_triple_values(void *result, const void *left, const void *right, int right_sign);

/**
 * @brief Apply portable balanced three-word arithmetic and the owner's checked growth policy.
 * @param result Required live private destination, unchanged numerically on failure; either input may alias it.
 * @param left Borrowed normalised three-word payload, unchanged unless it aliases result, never retained.
 * @param right Borrowed normalised three-word payload, unchanged unless it aliases result, never retained.
 * @param right_sign Stored second sign for addition, or its negation for subtraction; minus one or one.
 * @return true for an exact signed result; false on size/allocation failure with ordinary error reporting.
 * Native code delegates insufficient capacity before mutation. Readable spans and threading requirements
 * match numz_add_triple_values(); no input storage is retained.
 */
bool numz_add_triple_values_fallback(void *result, const void *left, const void *right, int right_sign);

/**
 * @brief Combine ordered unequal integer magnitudes after the owner has selected the result sign.
 * @param result Writable live owner, allowed to equal either input exactly.
 * @param large Borrowed normalised payload with strictly more significant words than small; at least three.
 * @param small Borrowed normalised payload with zero through three significant words; never retained.
 * @param sign Final non-zero result sign, either minus one or one.
 * @param add true to add magnitudes; false to subtract small from large.
 * @param small_count Significant count of small, already established by its caller, from zero through three.
 * @return true on success; false on capacity or allocation failure, preserving the previous numerical result.
 * Views need only their significant readable words. The selected native implementation completes three through
 * five-word/one-through-three-word combinations locally. Larger magnitudes with one through three words resolve
 * their carry/borrow prefix, publish the known length and share the existing copy kernel for the untouched high span.
 * Remaining carry/borrow propagation uses that same shared tail. Growth retains
 * the owner's storage policy. Independent owners permit concurrent calls; shared mutation needs serialisation.
 */
bool numz_combine_short_values(void *result, const void *large, const void *small,
                               int sign, bool add, size_t small_count);

/**
 * @brief Apply the portable signed policy and checked storage growth for ordered unequal magnitudes.
 * @param result Writable live owner, allowed to alias either input exactly.
 * @param large Borrowed larger normalised payload with at least three significant words; never retained.
 * @param small Borrowed strictly shorter normalised payload with at most three significant words.
 * @param sign Final non-zero result sign, either minus one or one.
 * @param add true for magnitude addition; false for magnitude subtraction.
 * @param small_count Significant count of small, already established by its caller, from zero through three.
 * @return true on success; false on capacity or allocation failure without changing the previous numerical result.
 * The selected native implementation delegates zero inputs and growth here. Readable-span, lifetime and
 * external serialisation requirements match numz_combine_short_values(). No borrowed storage is retained.
 */
bool numz_combine_short_values_fallback(void *result, const void *large, const void *small,
                                        int sign, bool add, size_t small_count);

/**
 * @brief Multiply a normalised two-word integer by a one- or two-word integer.
 * @param left Borrowed live integer payload with exactly two significant words, not retained.
 * @param right Borrowed live payload with one or two significant words; may equal left, not retained.
 * @param result Writable live owner, allowed to equal either input exactly.
 * @return true on success; false on capacity or allocation failure, preserving the previous numerical result.
 * The native entry completes the capacity check, signed product and normalisation without a nested word-kernel
 * call. Rare growth uses the owner's existing transactional policy. Only significant input words are read;
 * no borrowed storage is retained. Independent owners permit concurrent calls; shared mutation needs serialisation.
 */
bool numz_multiply_pair_values(const void *left, const void *right, void *result);

/**
 * @brief Apply the portable short-product policy and checked owner growth.
 * @param left Borrowed live payload with exactly two significant words, not retained.
 * @param right Borrowed live payload with one or two significant words; may equal left, not retained.
 * @param result Writable live owner, allowed to alias either input exactly.
 * @return true on success; false on capacity or allocation failure without changing the previous numerical result.
 * This is also the native entry's rare growth fallback. Readable-span, lifetime and shared-mutation requirements
 * match numz_multiply_pair_values(); no storage is retained.
 */
bool numz_multiply_pair_values_fallback(const void *left, const void *right, void *result);

/**
 * @brief Capture a proved wide native product using portable arithmetic and ordinary scope registration.
 * @param left Unsigned native magnitude whose upper 64-bit word is non-zero, captured by value.
 * @param right Unsigned native magnitude whose upper 64-bit word is non-zero, captured by value.
 * @param negative Whether the non-zero result is negative.
 * @return Independently owned exact product, released with num_destroy(), or invalid on allocation failure.
 * Native code delegates active temporary scopes here. No input storage escapes; independent calls are reentrant.
 */
number_t numz_product_u128_owned_fallback(unsigned __int128 left, unsigned __int128 right, bool negative);
