/**
 * @file calc_core_internal.h
 * @brief Controlled calculator precision, opaque numerical operations and parser declarations.
 *
 * Native calculator sources and authorised tests share these declarations. Operation callbacks, dispatch
 * storage and controller representation remain private in src. Desktop callers normally use calc_engine.h
 * and calc_functions.h; this interface neither includes implementation headers nor exposes their layouts.
 */
#if !defined(MARS_SHARED_CALC_INTERNAL_ACCESS) && \
    (!defined(__INTELLISENSE__) || !defined(__INCLUDE_LEVEL__) || __INCLUDE_LEVEL__ > 0)
#error "Define MARS_SHARED_CALC_INTERNAL_ACCESS immediately before including calc_core_internal.h"
#endif
#ifndef MARS_SHARED_CALC_CORE_INTERNAL_H
#define MARS_SHARED_CALC_CORE_INTERNAL_H

#include <stdint.h>

#include "calc_engine.h"

/** @brief Private forward numeric replay list, owned by the calculator controller. */
typedef struct _calc_replay_t calc_replay_t;

/** @brief Extra binary working precision retained behind the selected display precision. */
enum { CALC_GUARD_BITS = 32, CALC_MAX_WORKING_PRECISION = 262144 + CALC_GUARD_BITS };

/** @brief Baseline exact-integer capacity in bits; a higher working precision raises this capacity. */
enum { CALC_EXACT_INTEGER_BITS = 65536 };

/** @brief Baseline work allowance for one ordinary desktop calculator transaction. */
enum { CALC_OPERATION_WORK_LIMIT = 10000000 };

/**
 * @brief Choose a bounded desktop work allowance for a new transaction or a session replay.
 * @param calculator Borrowed controller, or NULL for an empty calculation.
 * @param replay Whether the transaction may recompute saved operands, including precision changes and Undo/Redo.
 * @return Ordinary allowance, or that allowance per retained instruction plus one new transaction when replaying.
 * The bounded replay length keeps the calculation within uint64_t. This conservative, allocation-free query
 * does not alter state, cancellation or deadlines; desktop callers retain the same ten-second time limit.
 */
uint64_t calc_work_limit(const calc_t *calculator, bool replay);

/**
 * @brief Round oversized exact integer components to manageable floating-point calculator values.
 * @param value Owned numeric value, consumed even on failure; small exact components remain exact.
 * @param bits Guarded working precision from 53 to CALC_MAX_WORKING_PRECISION.
 * @return Owned result released with num_destroy(), or NUM_NAN on invalid precision/allocation failure.
 * Integers exceeding max(CALC_EXACT_INTEGER_BITS, bits) bits use the slider's maximum stored precision,
 * or the selected custom precision when higher, with floating display metadata. Guard bits are used during
 * arithmetic rather than appended to that stored mantissa. Components are independent; global precision is unchanged.
 */
number_t calc_value_bound(number_t value, unsigned bits);

/**
 * @brief Retain the stored precision of an oversized floating integer when it becomes an operand.
 * @param value Borrowed numeric value. @param bits Caller-selected guarded working precision.
 * @return Required working bits, including arithmetic guards, capped at CALC_MAX_WORKING_PRECISION.
 * Ordinary operands leave bits unchanged. This query allocates nothing and does not change numerical precision.
 */
unsigned calc_value_precision(number_t value, unsigned bits);

/** @brief Opaque numerical operation; callback and angular dispatch layout remain in the implementation. */
typedef struct _calc_operation_t calc_operation_t;

/**
 * @brief Look up a case-sensitive operation with a compact perfect hash and a final name check.
 * @param name Borrowed NUL-terminated name.
 * @return Process-lifetime descriptor, or NULL for an unknown name; no allocation occurs.
 */
const calc_operation_t *calc_operation_find(const char *name);

/**
 * @brief Execute a validated operation without consuming its arguments.
 * Approximate arguments use temporary copies at the caller's current working precision; exact values are retained.
 * @param operation Borrowed descriptor. @param arguments Borrowed count-element array, or NULL for zero arguments.
 * @param count Actual argument count, validated against the descriptor.
 * @param angles Selected angular convention, applied only to catalogue-marked circular arguments/results.
 * @return Owned result released with num_destroy(), or NUM_NAN on invalid input, excessive powers or failure.
 */
number_t calc_operation_run(const calc_operation_t *operation, const number_t *arguments, unsigned count,
                            calc_angle_mode_t angles);

/**
 * @brief Format visible grid components, omitting an absent real or imaginary component.
 * @param value Borrowed finite native number; never consumed or changed.
 * @param precision Selected display precision in bits, excluding guards, from 53 to 262144.
 * @param fraction True for fraction presentation; false for selected-precision decimal components.
 * @param[out] imaginary_line Optional output: one-based imaginary line, or zero when absent or on failure.
 * @return Owned UTF-8 text released with string_free(), or NULL for invalid input or allocation failure.
 * Uses the ordinary display's component-visibility and rounding rules. Two visible components use separate
 * lines; a purely imaginary value uses one line without a leading plus. An imaginary line includes its sign;
 * floating-display zero is 0.0, including when its stored value is exact. The grid supplies an inline i and an
 * aligned overflow marker. No rendered text is parsed. The caller's numerical
 * context is restored before returning.
 */
string_t *calc_value_grid_text(number_t value, unsigned precision, bool fraction, unsigned *imaginary_line);

/**
 * @brief Parse and evaluate bounded numeric infix input at the caller-selected precision.
 * @param input Borrowed text, at most CALC_INPUT_LIMIT bytes. @param previous Borrowed previous result for ans.
 * @param error Required output for a borrowed static diagnostic; NULL text on success.
 * @param angles Angular convention shared by every nested function call.
 * @return Owned number released with num_destroy(), or NUM_NAN on failure; no calculator state is changed.
 */
number_t calc_parse(const char *input, number_t previous, const char **error, calc_angle_mode_t angles);

#endif
