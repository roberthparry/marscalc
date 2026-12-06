/**
 * @file calc_tutorial_internal.h
 * @brief Shared worked examples and mode-appropriate teaching traces for the guide and calculator checks.
 *
 * This declaration-only interface exposes teaching data without GTK or calculator implementation layouts.
 * The Help renderer shows RPN stack snapshots or one Infix display after each key. Executable guide checks
 * replay the same actions through the ordinary calculator API. Mathematical and practice records are immutable
 * and have process lifetime. Infix traces own independent prefix snapshots and require explicit release.
 */
#if !defined(MARS_SHARED_CALC_INTERNAL_ACCESS) && \
    (!defined(__INTELLISENSE__) || !defined(__INCLUDE_LEVEL__) || __INCLUDE_LEVEL__ > 0)
#error "Define MARS_SHARED_CALC_INTERNAL_ACCESS immediately before including calc_tutorial_internal.h"
#endif
#ifndef MARS_CALC_TUTORIAL_INTERNAL_H
#define MARS_CALC_TUTORIAL_INTERNAL_H

#include <stddef.h>
#include <stdbool.h>

/** @brief Kinds of real calculator action represented by a teaching key press. */
typedef enum {
    CALC_TUTORIAL_DIGIT, /**< Append one digit to the pending entry without changing the committed stack. */
    CALC_TUTORIAL_ENTER, /**< Commit the pending entry, or duplicate X when it is empty. */
    CALC_TUTORIAL_CONSTANT, /**< Push the named constant above any pending entry. */
    CALC_TUTORIAL_OPERATION, /**< Apply the named numerical operation to the stack and any pending entry. */
    CALC_TUTORIAL_CLEAR, /**< Clear the calculation, pending entry and stored memory. */
    CALC_TUTORIAL_CONTROL /**< Apply a stack control without changing pending digits. */
} calc_tutorial_action_t;

/** @brief One key press and its resulting teaching state; all strings are borrowed and immutable. */
typedef struct {
    const char *key; /**< Actual keypad caption, including Enter↑ for the RPN entry key. */
    const char *style; /**< Existing keypad CSS class used by the illustration. */
    calc_tutorial_action_t action; /**< Ordinary calculator action to replay in the native guide check. */
    const char *operation; /**< Digit, constant name or numerical operation consumed by that action. */
    const char *entry; /**< Pending entry after the key press; the empty string denotes no unfinished number. */
    unsigned depth; /**< Number of committed stack values, from zero to four in these lessons. */
    const char *values[4]; /**< Mathematical values from the stack's bottom to its top, X; unused slots are NULL. */
    const char *note; /**< Explanation of this key's effect on entry, operands or an intermediate result. */
} calc_tutorial_step_t;

/** @brief One worked calculation with algebra, setup instructions and a complete key-by-key trace. */
typedef struct {
    const char *title; /**< Reader-facing lesson title. */
    const char *algebra; /**< Complete mathematical expression in readable Unicode notation. */
    const char *numerator; /**< Numerator for the native fraction illustration, or NULL for a single-line expression. */
    const char *denominator; /**< Denominator paired with numerator, or NULL for a single-line expression. */
    const char *suffix; /**< Algebra following the fraction, or NULL. */
    const char *infix; /**< Parseable Infix input giving the same answer in the selected angle mode. */
    const char *answer; /**< Exact mathematical answer in parseable calculator notation. */
    const char *setup; /**< Required entry convention, angle units and modifier states. */
    const char *explanation; /**< Evaluation plan and algebraic working. */
    const calc_tutorial_step_t *steps; /**< Opening steps, shared between the angle variants. */
    const calc_tutorial_step_t *angle_steps; /**< Angle-specific input, or NULL when the lesson is angle-independent. */
    const calc_tutorial_step_t *final_steps; /**< Shared steps following angle input, or NULL when unused. */
    size_t initial_count; /**< Opening segment length. */
    size_t angle_count; /**< Angle-specific segment length. */
    size_t final_count; /**< Final segment length. */
    size_t count; /**< Number of steps, including each individual digit and the initial AC. */
} calc_tutorial_t;

/** @brief Count immutable worked examples. @return Process-lifetime tutorial count; no allocation occurs. */
size_t calc_tutorial_count(void);

/** @brief Input actions used by Infix walkthroughs; incomplete input is never evaluated. */
typedef enum {
    CALC_INFIX_SELECT, /**< Select the preceding entry using Ctrl+A before replacing it. */
    CALC_INFIX_CLEAR, /**< Press AC and show the cleared display. */
    CALC_INFIX_TYPE, /**< Type one printable ASCII character into the expression. */
    CALC_INFIX_KEYPAD, /**< Click an actual calculator key, inserting its full source fragment. */
    CALC_INFIX_EVALUATE /**< Press = to evaluate the complete expression. */
} calc_infix_action_t;

/** @brief One immutable Infix teaching snapshot, borrowed from its owning trace. */
typedef struct {
    char key[24]; /**< Typed character, keyboard chord or actual keypad label, including its terminator. */
    calc_infix_action_t action; /**< Keyboard or calculator action represented by this snapshot. */
    const char *display; /**< Single display after this key; expressions remain unevaluated until =. */
    const char *note; /**< Reader-facing explanation of typing, clearing or evaluating. */
    const char *input; /**< Inserted fragment; empty for square editing, NULL for non-insertion keyboard actions. */
    const char *style; /**< Keypad CSS class, or NULL for a physical keyboard illustration. */
} calc_infix_step_t;

/** @brief Owned Infix key-by-key teaching trace; release with calc_infix_trace_free(). */
typedef struct _calc_infix_trace_t calc_infix_trace_t;

/**
 * @brief Build a keyboard trace containing Ctrl+A, Backspace, each source character and Enter.
 * @param input Borrowed printable ASCII expression, copied into independent prefix snapshots; must be non-empty.
 * @param answer Borrowed expected display after =, copied without performing mathematical evaluation.
 * @return Owned trace for calc_infix_trace_free(), or NULL for invalid input, overflow or allocation failure.
 * The bounded teaching input must not exceed 1024 bytes. No calculator, GTK, global precision or saved state is accessed.
 */
calc_infix_trace_t *calc_infix_trace_new(const char *input, const char *answer);

/**
 * @brief Build an actual keypad trace for a worked lesson, including function and constant buttons.
 * @param index Zero-based worked-lesson index. @param degrees True for DEG angle input; false for RAD.
 * @return Owned trace for calc_infix_trace_free(), or NULL on invalid index/allocation failure.
 * Snapshots show constant symbols exactly as inserted by Infix buttons; evaluation yields a numerical result.
 * No calculator values, global precision, GTK or saved state are accessed.
 */
calc_infix_trace_t *calc_infix_keypad_trace_new(size_t index, bool degrees);

/**
 * @brief Release a trace and its display snapshots. @param trace Owned trace; NULL is accepted.
 * @note All borrowed steps and display pointers become invalid. Requires no GTK or numerical cleanup.
 */
void calc_infix_trace_free(calc_infix_trace_t *trace);

/**
 * @brief Count teaching steps. @param trace Borrowed trace, or NULL.
 * @return Number of physical keyboard or keypad steps, or zero for NULL; no allocation occurs.
 */
size_t calc_infix_trace_count(const calc_infix_trace_t *trace);

/**
 * @brief Borrow a teaching step by direct index.
 * @param trace Borrowed trace. @param index Zero-based step position.
 * @return Immutable step valid until trace release, or NULL for invalid input; no ownership transfers.
 */
const calc_infix_step_t *calc_infix_trace_step(const calc_infix_trace_t *trace, size_t index);

/**
 * @brief Borrow a worked example without constructing calculator state or evaluating any mathematics.
 * @param index Zero-based lesson position.
 * @param degrees True for DEG instructions; false for RAD instructions. The calculator itself is never changed.
 * @return Immutable process-lifetime record, or NULL outside the range. No ownership transfers.
 */
const calc_tutorial_t *calc_tutorial_at(size_t index, bool degrees);

/**
 * @brief Borrow one key press through the shared opening, angle input and final trace segments.
 * @param tutorial Borrowed lesson; NULL is accepted. @param index Zero-based key-press position.
 * @return Immutable process-lifetime step, or NULL for invalid input. Uses direct indexing without a scan or allocation.
 */
const calc_tutorial_step_t *calc_tutorial_step_at(const calc_tutorial_t *tutorial, size_t index);

/** @brief One practice key; all strings are borrowed for the process lifetime. */
typedef struct {
    const char *caption; /**< Keypad label shown in the answer's solution sequence. */
    const char *style; /**< Existing keypad style used to illustrate this key. */
    calc_tutorial_action_t action; /**< Ordinary calculator action consumed by the native guide check. */
    const char *operation; /**< Digit, constant, numerical operation or stack control name. */
    const char *infix_input; /**< Literal fragment inserted by this Infix key, or NULL for RPN-only controls. */
} calc_practice_key_t;

/** @brief One immutable practice question and its independently revealable answer. */
typedef struct {
    const char *title; /**< Short numbered exercise heading. */
    const char *algebra; /**< Mathematical question in readable Unicode. */
    const char *infix; /**< Equivalent parseable expression in the selected angle convention. */
    const char *answer; /**< Expected result in parseable calculator notation. */
    const char *working; /**< Explanation of the suggested RPN approach. */
    const unsigned char *keys; /**< Private direct indices identifying the suggested calculator key presses. */
    size_t count; /**< Number of keys, including AC and each individual digit. */
    const char *infix_working; /**< Mathematical working without RPN-specific stack instructions. */
} calc_practice_t;

/** @brief Count the practice subjects. @return Fixed count; no allocation or calculation occurs. */
size_t calc_practice_count(void);

/**
 * @brief Borrow one exercise adapted to the current angle convention.
 * @param index Zero-based exercise position. @param degrees True for DEG; false for RAD.
 * @return Immutable process-lifetime record, or NULL outside the range; no ownership transfers.
 */
const calc_practice_t *calc_practice_at(size_t index, bool degrees);

/**
 * @brief Borrow one suggested key press using direct indexing without allocation or text parsing.
 * @param practice Borrowed exercise; NULL is accepted. @param index Zero-based key position.
 * @return Immutable process-lifetime key, or NULL for invalid input; no ownership transfers.
 */
const calc_practice_key_t *calc_practice_key_at(const calc_practice_t *practice, size_t index);

/**
 * @brief Count actual Infix keypad presses for a practice exercise, including AC and =.
 * @param index Zero-based exercise position. @param degrees True for DEG; false for RAD.
 * @return Number of authored presses, or zero for an invalid exercise. No allocation or evaluation occurs.
 */
size_t calc_practice_infix_key_count(size_t index, bool degrees);

/**
 * @brief Borrow an actual Infix keypad press from an authored practice solution.
 * @param index Zero-based exercise position. @param degrees True for DEG; false for RAD.
 * @param position Zero-based key position, including initial AC and final =.
 * @return Immutable process-lifetime key, or NULL for an invalid exercise or position. No ownership transfers.
 * Captions and insertion fragments represent calculator buttons, including function-opening parentheses.
 */
const calc_practice_key_t *calc_practice_infix_key_at(size_t index, bool degrees, size_t position);

/** @brief One consecutive stage of an authored practice sequence; the title has process lifetime. */
typedef struct {
    const char *title; /**< Borrowed stage description, or NULL for a short sequence needing no subdivision. */
    size_t first; /**< Zero-based first key in the existing RPN or Infix sequence. */
    size_t count; /**< Number of consecutive keys; every sequence key belongs to exactly one stage. */
} calc_practice_group_t;

/**
 * @brief Count logical stages in an exercise's actual keypad sequence.
 * @param index Zero-based practice index. @param rpn True for RPN; false for Infix.
 * @return Stage count, or zero for an invalid exercise. A short sequence has one untitled stage.
 * No allocation, parsing, evaluation or state changes occur; DEG and RAD have the same stage count.
 */
size_t calc_practice_group_count(size_t index, bool rpn);

/**
 * @brief Read a logical stage without changing or duplicating the authored key sequence.
 * @param index Zero-based practice index. @param rpn True for RPN; false for Infix.
 * @param degrees True for DEG; false for RAD. @param position Zero-based stage position.
 * @param group Required caller-owned output; cleared on failure when non-NULL.
 * @return True for a valid stage, false for invalid arguments. The output owns no resources and needs no release.
 * Stage lookup uses direct indexing; titles are immutable and borrowed for the process lifetime.
 */
bool calc_practice_group_at(size_t index, bool rpn, bool degrees, size_t position, calc_practice_group_t *group);

#endif
