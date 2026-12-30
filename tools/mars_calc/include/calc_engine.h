/**
 * @file calc_engine.h
 * @brief Native desktop calculator state, numeric entry and reversible stack operations.
 *
 * The GTK interface and headless regressions use this application interface. All arithmetic belongs to
 * libmarsnum; no symbolic expression, matrix or browser dependency is required. Instances own their operands,
 * memory and bounded undo snapshots. Confine an instance to one thread at a time and do not change the process
 * default numeric precision concurrently with evaluation. Returned strings and numeric copies are caller-owned.
 * Integer components exceeding 65536 bits (or a higher working precision) are stored as 6656-bit floating-point
 * values, retaining a higher custom precision when selected. Display precision remains independently selectable.
 */
#ifndef MARS_CALC_ENGINE_H
#define MARS_CALC_ENGINE_H

#include <stdbool.h>
#include <stddef.h>

#include "number-t.h"
#include "string-t.h"

/** @brief Opaque calculator state; release with calc_free(). */
typedef struct _calc_t calc_t;

/** @brief Numeric entry convention; changing mode preserves the stack and result. */
typedef enum {
    CALC_INFIX, /**< Evaluate ordinary numeric expressions. */
    CALC_RPN   /**< Enter operands and explicitly apply operations. */
} calc_mode_t;

/** @brief Angular convention for circular functions and DMS input; hyperbolic functions are unaffected. */
typedef enum {
    CALC_RADIANS, /**< Circular arguments and inverse-function results use radians. */
    CALC_DEGREES  /**< Circular arguments and inverse-function results use degrees. */
} calc_angle_mode_t;

/** @brief Maximum retained operands; overflow fails without discarding existing entries. */
enum { CALC_STACK_LIMIT = 64 };

/** @brief Maximum input bytes; accommodates full real and complex literals at the 262144-bit precision limit. */
enum { CALC_INPUT_LIMIT = 262144 };

/** @brief Temporary answer presentation; stored values and preferences are independent of this choice. */
typedef enum {
    CALC_DECIMAL, /**< Ordinary decimal output; oversized integers already use bounded floating-point storage. */
    CALC_FRACTION, /**< Proper fractions or mixed numbers, including convincing approximations; stored values are unchanged. */
    CALC_PERCENT, /**< A real proportion displayed multiplied by 100 with a percent sign. */
    CALC_DMS, /**< Degrees, minutes and seconds, interpreting the selected angular unit. */
    CALC_PRESENTATION_COUNT /**< Number of valid presentation choices; not itself a presentation. */
} calc_presentation_t;

/**
 * @brief Allocate an empty calculator with a 256-bit display selection and thirty-two guard bits.
 * @return Owned state released with calc_free(), or NULL on allocation failure.
 */
calc_t *calc_new(void);

/**
 * @brief Clone values, settings and bounded Undo/Redo histories for an independent calculation transaction.
 * @param calculator Borrowed exclusively accessed state.
 * @return Owned independent state released with calc_free(), or NULL on allocation failure.
 */
calc_t *calc_clone(const calc_t *calculator);

/** @brief Release all values and Undo/Redo snapshots; accepts NULL. @param calculator Owned calculator. */
void calc_free(calc_t *calculator);

/**
 * @brief Select an entry convention while preserving the complete RPN stack and parked Infix answer.
 * @param calculator Borrowed state. @param mode CALC_INFIX or CALC_RPN.
 * @return True on success; false for invalid arguments, a full destination stack or allocation failure, preserving state.
 * @note A newly committed Infix answer becomes a new X above every existing RPN operand. It transfers only once;
 * switching modes without a new Infix calculation does not duplicate it. Each mode retains its numerical sources
 * for precision replay, and an available legacy answer also seeds an empty RPN stack.
 * Mode switches preserve Undo and Redo and never become history entries. History traversal keeps the selected mode.
 */
bool calc_set_mode(calc_t *calculator, calc_mode_t mode);

/** @brief Inspect the entry convention. @param calculator Borrowed state. @return Mode, or CALC_INFIX for NULL. */
calc_mode_t calc_mode(const calc_t *calculator);

/**
 * @brief Select the angular convention without modifying stored numbers or undo history.
 * @param calculator Borrowed exclusively accessed state. @param mode CALC_RADIANS or CALC_DEGREES.
 * @return True on success; false for invalid arguments, preserving the current convention.
 */
bool calc_set_angle_mode(calc_t *calculator, calc_angle_mode_t mode);

/** @brief Inspect the angular convention. @param calculator Borrowed state. @return Mode, or CALC_RADIANS for NULL. */
calc_angle_mode_t calc_angle_mode(const calc_t *calculator);

/**
 * @brief Select display precision, retaining thirty-two additional working bits for approximate calculations.
 * @param calculator Borrowed state. @param bits Integral precision from 53 to 262144.
 * @return True on success; false for an invalid request, allocation failure or cancellation, with state unchanged.
 * @note Replays original literals, named constants and operations at bits + 32 for every stack operand, MS,
 * the visible answer and parked Infix answer. Calls retain their original angular convention. Random draws and
 * legacy values without sources are frozen; increasing precision cannot invent digits for them. Exact values
 * retain their native exact representation within numerical resource limits. Undo restores preceding calculation
 * sources at the current selection. The caller's default numeric precision is unchanged; use exclusively from one thread.
 */
bool calc_set_precision(calc_t *calculator, unsigned bits);

/** @brief Inspect selected display precision, excluding guard bits. @param calculator Borrowed state. @return Bits, or zero. */
unsigned calc_precision(const calc_t *calculator);

/**
 * @brief Evaluate an infix entry or push an RPN operand; empty RPN entry duplicates the top operand.
 * @param calculator Borrowed state, used exclusively during evaluation.
 * @param input Borrowed numeric input; at most CALC_INPUT_LIMIT bytes. Parsed source tokens are copied for replay.
 * @return True after committing a reversible result; false with calc_error() and all values preserved.
 * @note Accepts ordinary division, the fraction slash ⁄, Unicode fraction glyphs and mixed forms such as 2½.
 * Circular functions follow calc_angle_mode(). Numeric precision is selected and restored before return.
 */
bool calc_enter(calc_t *calculator, const char *input);

/**
 * @brief Push a numeric entry above an optional pending RPN operand as one reversible transaction.
 * @param calculator Borrowed RPN state, used exclusively during evaluation.
 * @param input Borrowed non-empty numeric expression or constant name, evaluated at the selected precision.
 * @param pending Borrowed numeric entry, or an empty string; both inputs are evaluated against the existing answer.
 * @return True after pushing the pending value, if present, followed by the input value. False on invalid arguments,
 * parsing, allocation, cancellation or stack overflow, preserving all values and undo history; see calc_error().
 * @note Source tokens are copied for replay. One Undo reverses both pushes; caller numeric precision is restored.
 */
bool calc_push(calc_t *calculator, const char *input, const char *pending);

/**
 * @brief Apply a unary or nullary catalogue function directly to the current Infix answer.
 * @param calculator Borrowed Infix state, used exclusively during evaluation.
 * @param operation Borrowed exact catalogue name; never retained.
 * @param argument_count Zero to generate a new value, or one to use the stored answer without text conversion.
 * @return True after committing one reversible answer. False on invalid mode/arity, a missing operand, cancellation,
 * allocation or mathematical failure, with values, the RPN stack and undo history preserved; see calc_error().
 * @note Circular functions follow the selected angular unit. The caller's numeric precision is restored before return.
 */
bool calc_apply_answer(calc_t *calculator, const char *operation, unsigned argument_count);

/**
 * @brief Apply a numeric operation to the RPN stack, optionally entering a pending operand atomically.
 * @param calculator Borrowed state in CALC_RPN mode.
 * @param operation Borrowed operation name, for example "/", "sqrt" or "sin"; names are case-sensitive.
 * @param pending Borrowed numeric entry, or an empty string; never retained.
 * @return True on commit; false on invalid input, insufficient operands or mathematical failure, preserving state.
 * @note All fixed-arity catalogue functions are available. Variable-argument functions require calc_apply_n().
 */
bool calc_apply(calc_t *calculator, const char *operation, const char *pending);

/**
 * @brief Apply a function with an explicit argument count to the RPN stack, including any pending operand.
 * @param calculator Borrowed RPN state, accessed exclusively during the call.
 * @param operation Borrowed exact catalogue name. @param argument_count Number of operands, from zero to 64.
 * @param pending Borrowed numeric entry, or an empty string; never retained.
 * @return True on reversible commit; false on wrong arity, insufficient operands, invalid input or numerical failure.
 * Failure preserves the result, stack and undo history. Arguments are consumed in order from oldest to newest.
 */
bool calc_apply_n(calc_t *calculator, const char *operation, unsigned argument_count, const char *pending);

/**
 * @brief Perform swap, dup, drop, roll_up, roll_down, ms, mr, undo, redo or a complete clear.
 * @param calculator Borrowed state. @param action Borrowed case-sensitive control name.
 * @return True on success; false on unavailable operands, empty memory/history, unknown action or allocation failure.
 * @note At most sixteen snapshots are retained. Actions never consume a pending UI entry.
 * Clear starts a fresh calculation: answer, both mode caches, stack, MS, Undo, Redo and the old replay list are discarded.
 * Clear itself cannot be undone. Successful new transactions retain an Undo snapshot and discard Redo; failed
 * operations and no-ops preserve both histories. Undo/Redo restore the selected mode's values at current precision,
 * never the mode selection itself. Both directions survive calc_clone() and saved-session restoration.
 * RPN rolls rotate the whole stored stack: roll_down moves the top operand to the bottom; roll_up reverses it.
 * Rolling one operand is a successful no-op without adding undo history; an empty stack or Infix mode fails.
 */
bool calc_action(calc_t *calculator, const char *action);

/** @brief Inspect stack depth. @param calculator Borrowed state. @return Retained operand count, or zero. */
size_t calc_depth(const calc_t *calculator);

/**
 * @brief Copy an operand without converting it to display text.
 * @param calculator Borrowed state. @param index Zero-based index from the bottom of the stack.
 * @return Owned numeric clone released with num_destroy(), or NUM_NAN for an invalid index/allocation failure.
 */
number_t calc_stack_value(const calc_t *calculator, size_t index);

/**
 * @brief Copy the last result, preserving its original precision.
 * @param calculator Borrowed state.
 * @return Owned clone released with num_destroy(), or NUM_NAN if no result exists.
 */
number_t calc_result(const calc_t *calculator);

/**
 * @brief Format a finite value in decimal without modifying its numerical representation.
 * @param value Borrowed real or complex number. @param precision Selected display precision in bits.
 * @return Owned text released with string_free(), or NULL for invalid input, precision outside 53–262144 or failure.
 * @note Exact integers exceeding the selected significant-digit budget use rounded scientific notation;
 * their native values and complete clipboard representations remain exact. Approximate complex components whose
 * normalised magnitude is less than 10^-d are omitted, where d is the selected decimal digit count; exact components remain.
 * Remaining components round to d significant digits. The native value and its guard bits remain unchanged, including
 * components omitted from the display. Caller precision is restored; clipboard output retains the stored value.
 */
string_t *calc_value_text(number_t value, unsigned precision);

/**
 * @brief Format the last result in decimal at the selected precision, hiding retained guard digits.
 * @param calculator Borrowed state.
 * @return Owned UTF-8 text released with string_free(), or NULL without a result/on allocation failure.
 * @note Exact fractions are rounded only for this display using calculator precision; the stored value remains exact.
 */
string_t *calc_result_text(const calc_t *calculator);

/**
 * @brief Render the current answer as decimal, fraction, percentage or DMS without changing its value or undo history.
 * @param calculator Borrowed state, exclusively accessed while formatting. @param presentation Requested display choice.
 * @return Owned UTF-8 text released with string_free(), or NULL for invalid input, an unavailable result or failure.
 * Percent and DMS require finite real values. Fraction display uses mixed numbers for improper rational components,
 * for example 5/3 becomes 1⅔; exact values are never rounded or restricted by the approximation size limit.
 * For inferred fractions, denominator digit counts cannot exceed two-thirds of the selected precision,
 * and large powers of ten are rejected.
 * Repeating groups must continue through the selected precision. Unsuitable components retain decimal output.
 * @note Percentages scale only the displayed text. Decimal restores the original value, unit and stored precision.
 */
string_t *calc_result_present(const calc_t *calculator, calc_presentation_t presentation);

/**
 * @brief Format a real angle in the selected unit as signed degrees, minutes and seconds.
 * @param calculator Borrowed state, accessed exclusively during formatting.
 * @param decimal_places Optional fractional-second places, from zero to 78913; trailing zeroes are omitted.
 * @return Owned text released with string_free(), or NULL without a finite real result, on invalid places or failure.
 * @note Seconds are rounded before decomposition, carrying through minutes and degrees. Stored values are unchanged.
 * RAD values are converted to degrees for presentation; DEG values already represent decimal degrees.
 * Returning to decimal uses the unchanged original value and precision. Negative zero retains its sign where supported.
 */
string_t *calc_result_dms_text(const calc_t *calculator, unsigned decimal_places);

/**
 * @brief Serialise the complete answer as calculator input suitable for the clipboard.
 * @param calculator Borrowed state.
 * @return Owned text released with string_free(), or NULL without a result/on allocation failure.
 * @note Exact fractions use numerator/denominator rather than display glyphs; complex components retain exactness.
 * Complex values use a signed imaginary coefficient followed directly by i, without extra parentheses or asterisk.
 */
string_t *calc_result_input_text(const calc_t *calculator);

/**
 * @brief Borrow the latest diagnostic.
 * @param calculator Borrowed state.
 * @return Borrowed text valid until the next operation or destruction; an empty string denotes success.
 */
const char *calc_error(const calc_t *calculator);

#endif
