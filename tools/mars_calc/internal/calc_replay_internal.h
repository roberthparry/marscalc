/**
 * @file calc_replay_internal.h
 * @brief Controlled internal linear numeric instruction lists for calculator precision replay and session snapshots.
 *
 * Both entry modes record the same forward-only list. Operands identify earlier results directly; stack
 * movement shares positions. Copy-on-write pages keep worker snapshots independent without copying every
 * instruction. Cached numerical values remain in the controller, outside this immutable instruction data.
 */
#if !defined(MARS_SHARED_CALC_INTERNAL_ACCESS) && \
    (!defined(__INTELLISENSE__) || !defined(__INCLUDE_LEVEL__) || __INCLUDE_LEVEL__ > 0)
#error "Define MARS_SHARED_CALC_INTERNAL_ACCESS immediately before including calc_replay_internal.h"
#endif
#ifndef MARS_CALC_REPLAY_INTERNAL_H
#define MARS_CALC_REPLAY_INTERNAL_H

#include "calc_engine.h"
#define MARS_SHARED_CALC_INTERNAL_ACCESS
#include "calc_core_internal.h"

/** @brief Instruction and owned-text limits for one calculator replay list. */
enum { CALC_REPLAY_LIMIT = 65536, CALC_REPLAY_BYTES = 64 * 1024 * 1024 };

/** @brief Allocate an empty list. @return Owned list released with calc_replay_free(), or NULL on failure. */
calc_replay_t *calc_replay_new(void);

/**
 * @brief Share immutable pages with an independent list cursor.
 * @param source Borrowed list, possibly NULL. @return Owned clone released with calc_replay_free(), or NULL on failure.
 * @note Page references are atomic; each list cursor remains confined to one thread at a time.
 */
calc_replay_t *calc_replay_clone(const calc_replay_t *source);

/** @brief Release a list and its shared pages; accepts NULL. @param replay Owned list, no longer used afterwards. */
void calc_replay_free(calc_replay_t *replay);

/** @brief Read the finish position of a list. @param replay Borrowed list. @return Instruction count, or zero. */
size_t calc_replay_count(const calc_replay_t *replay);

/**
 * @brief Roll back uncommitted instructions without altering shared snapshots.
 * @param replay Borrowed owning list. @param count Earlier instruction count, at most the current count.
 * @return Nothing; NULL or invalid counts are ignored. Releases discarded owned instructions where possible.
 */
void calc_replay_truncate(calc_replay_t *replay, size_t count);

/**
 * @brief Append an original numeric literal or named constant.
 * @param replay Borrowed mutable list. @param text Borrowed NUL-terminated source, copied on success.
 * @param constant True for a registered constant identity, false for literal digits.
 * @return New one-based result position, or zero on invalid input, allocation failure or a resource limit.
 */
size_t calc_replay_source(calc_replay_t *replay, const char *text, bool constant);

/**
 * @brief Freeze an existing native number, including one random draw or a legacy session operand.
 * @param replay Borrowed mutable list. @param value Borrowed finite number, encoded losslessly without conversion.
 * @return New result position, or zero on invalid input, allocation failure or a resource limit.
 */
size_t calc_replay_frozen(calc_replay_t *replay, number_t value);

/**
 * @brief Append a typed operation referring only to already recorded operands.
 * @param replay Borrowed mutable list. @param operation Borrowed process-lifetime operation descriptor.
 * @param arguments Borrowed count-element array of nonzero earlier result positions.
 * @param count Actual arity. @param angles Captured angular convention for this operation.
 * @param value Borrowed computed result; nullary operations are frozen to avoid requesting another random draw.
 * @return New result position, or zero on invalid input, allocation failure or a resource limit.
 */
size_t calc_replay_call(calc_replay_t *replay, const calc_operation_t *operation, const size_t *arguments,
                        unsigned count, calc_angle_mode_t angles, number_t value);

/**
 * @brief Evaluate live result positions by playing the required instructions forward once.
 * @param replay Borrowed immutable list. @param roots Borrowed count-element array of nonzero result positions.
 * @param count Number of requested results. @param values Required zero-initialised count-element output array.
 * @param bits Working precision including guards. @return True on success, false on invalid data, failure or cancellation.
 * @note Successful outputs are owned and released with num_destroy(); failure clears all outputs. Caller precision
 * is restored. Frozen values never gain fabricated precision, and random draws are never repeated.
 * Intermediate limit arguments may be infinite; every requested output must be finite.
 */
bool calc_replay_evaluate(const calc_replay_t *replay, const size_t *roots, size_t count, number_t *values, unsigned bits);

/**
 * @brief Remove instructions unreachable from current values and bounded Undo snapshots.
 * @param replay Required owning list pointer, replaced only on success. @param roots Mutable count-element positions.
 * @param count Number of roots; zero roots are retained as unavailable provenance.
 * @return True on success, false on allocation, invalid-reference or resource failure, leaving all inputs unchanged.
 */
bool calc_replay_compact(calc_replay_t **replay, size_t *roots, size_t count);

/**
 * @brief Encode a validated forward instruction list as bounded length-prefixed text.
 * @param replay Borrowed list. @return Owned string released with string_free(), or NULL on failure.
 * @note Operand positions and original literal/constant spellings are retained; no numeric evaluation occurs.
 */
string_t *calc_replay_encode(const calc_replay_t *replay);

/**
 * @brief Decode bounded instructions, validating identifiers, arities and strictly earlier operand references.
 * @param text Borrowed complete record. @return Owned list released with calc_replay_free(), or NULL on failure.
 * @note Does not execute operation instructions or draw random numbers. Frozen numeric records are validated natively.
 */
calc_replay_t *calc_replay_decode(const string_t *text);

#endif
