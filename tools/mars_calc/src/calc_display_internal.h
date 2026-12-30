/**
 * @file calc_display_internal.h
 * @brief Private GTK entry/result display and optional full-area RPN register grid.
 *
 * Calculator window code uses this widget without treating rendered numbers as arithmetic input. Results
 * are replaced by fresh entry, or by ans-based continuation in Infix mode. The RPN grid has register headers,
 * adaptive complex rows and a separate pinned entry/result pane, even when the answer is also X. Compact
 * height stays fixed; a single bottom scrollbar moves both value panes while register headers stay visible.
 * Without the grid, the same compact answer renderer and scrollbar occupy the display without an Ans column.
 * Infix hides the grid without forgetting the user's choice. Diagnostics retain the underlying entry/result
 * for Escape recovery. The display keeps a fixed height; spare window height belongs to the keypad.
 * Calls belong to the GTK main thread.
 */
#if !defined(MARS_CALC_INTERNAL_ACCESS) && \
    (!defined(__INTELLISENSE__) || !defined(__INCLUDE_LEVEL__) || __INCLUDE_LEVEL__ > 0)
#error "Define MARS_CALC_INTERNAL_ACCESS immediately before including calc_display_internal.h"
#endif
#ifndef MARS_CALC_DISPLAY_INTERNAL_H
#define MARS_CALC_DISPLAY_INTERNAL_H

#include <gtk/gtk.h>

#include "string-t.h"
#include "calc_engine.h"
#include "calc_session.h"

/** @brief Owned display and optional stack pane; release with calc_display_free(). */
typedef struct _calc_display_t calc_display_t;

/**
 * @brief Parent a control within the answer area, independently of the register pane.
 * @param display Borrowed live display; NULL is ignored.
 * @param control Unparented widget transferred to the display's answer overlay; NULL is ignored.
 * @return Nothing; valid controls become children of the display's widget tree.
 * The control's native alignments determine placement within Ans. It does not contribute to display
 * measurement. The display's widget tree releases it. Call only on the GTK main thread; no reference is returned.
 */
void calc_display_add_answer_control(calc_display_t *display, GtkWidget *control);

/**
 * @brief Place an accessory above the imaginary-unit marker in the right-hand gutter, outside the number viewport.
 * @param display Borrowed live display on the GTK main thread; NULL is ignored.
 * @param control Unparented widget transferred to the display; NULL removes the current accessory.
 * @return Nothing. A parented control is ignored; valid controls become owned children of the display.
 * Replacing an accessory releases the old widget. Entry text, values and presentation are unchanged.
 * The gutter participates in layout, so the control cannot overlap the answer viewport or its unit marker.
 * The unit marker follows its actual text line rather than the accessory's vertical allocation.
 */
void calc_display_set_answer_accessory(calc_display_t *display, GtkWidget *control);

/**
 * @brief Show Copied briefly on the phone's Ans button after a successful clipboard write.
 * @param display Borrowed live display on the GTK main thread; NULL and desktop displays are ignored.
 * @return Nothing. Repeated confirmations restart the brief notice without changing values or layout.
 * The display owns the notice and removes its pending timeout when freed; no ownership transfers.
 */
void calc_display_copy_confirm(calc_display_t *display);

/**
 * @brief Capture the underlying entry or answer view without serialising an error or stack transcript as input.
 * @param display Borrowed display, accessed on the GTK main thread.
 * @param view Required zero-initialised output; receives an owned input string released by calc_session_view_clear().
 * @return True on success; false for invalid input or allocation failure. Numerical controller values are untouched.
 * Only display-related fields are populated; the caller may then add mode drafts and keypad modifiers.
 */
bool calc_display_capture_session(calc_display_t *display, calc_session_view_t *view);

/**
 * @brief Restore editable text or an answer presentation from a validated session.
 * @param display Borrowed display on the GTK main thread. @param calculator Borrowed restored controller.
 * @param view Borrowed session view; never consumed or evaluated as mathematics.
 * @return True on success; false on invalid input or unavailable presentation. No numerical values change.
 * The window restores the persistent Stack toggle separately after this underlying view has been restored.
 */
bool calc_display_restore_session(calc_display_t *display, const calc_t *calculator, const calc_session_view_t *view);

/** @brief Create a display initially showing zero. @return Owned state, or NULL on allocation failure. */
calc_display_t *calc_display_new(void);

/**
 * @brief Use a compact phone display with touch scrolling instead of text selection.
 * @param display Borrowed live display; NULL is ignored.
 * @param phone True for compact heights and touch panning without selection, false for desktop behaviour.
 * @return Nothing. Values, entry text, presentation and the saved Stack choice are unchanged.
 * Call only on the GTK main thread; no ownership transfers.
 */
void calc_display_set_phone(calc_display_t *display, bool phone);

/**
 * @brief Enlarge a phone's register viewport when landscape has no title bar.
 * @param display Borrowed live display; NULL and desktop displays are ignored.
 * @param landscape True for the expanded landscape register viewport; false restores the portrait viewport.
 * @return Nothing. Values and stack visibility are retained. Call on the GTK main thread.
 */
void calc_display_set_phone_landscape(calc_display_t *display, bool landscape);

/** @brief Release the display and its retained widget reference. @param display Owned state; NULL is accepted. */
void calc_display_free(calc_display_t *display);

/** @brief Borrow the display container for parenting. @param display Borrowed state. @return Widget, or NULL. */
GtkWidget *calc_display_widget(const calc_display_t *display);

/** @brief Borrow the sole editable text view. @param display Borrowed state. @return Text view, or NULL. */
GtkWidget *calc_display_editor(const calc_display_t *display);

/**
 * @brief Measure the phone's labelled Ans copy button, excluding the scrollable numerical value.
 * @param display Borrowed live display on the GTK main thread; NULL is rejected.
 * @param target Borrowed ancestor widget whose coordinates receive the measurement; NULL is rejected.
 * @param bounds Required output rectangle, written only on success.
 * @return True for a mapped phone copy button; false for invalid arguments, desktop or unrelated widget trees.
 * No widgets or numerical state change and no ownership transfers. The rectangle is a layout snapshot;
 * measure again after a resize or a change between stack and single-value views.
 */
bool calc_display_answer_copy_bounds(const calc_display_t *display, GtkWidget *target, graphene_rect_t *bounds);

/**
 * @brief Borrow the committed register grid, independently of the pending entry.
 * @param display Borrowed main-thread state; NULL is accepted.
 * @return Borrowed GtkGrid, or NULL; valid until the next stack refresh or calc_display_free(). Do not unref it.
 * Its three aligned columns contain register names, values and imaginary-unit markers. Short complex values
 * share one line; longer values have separate component lines, with an inline italic i and a fixed right marker
 * only while that unit is clipped. One bottom
 * scrollbar moves stack and answer values together while headers remain fixed.
 * The grid may be hidden in Infix; this does not disable its retained preference. Call on the GTK main thread.
 */
GtkWidget *calc_display_stack_grid(const calc_display_t *display);

/**
 * @brief Borrow actual pending input, excluding rendered results, stack text and diagnostics.
 * @param display Borrowed state.
 * @return Borrowed UTF-8 input valid until the next display mutation, or an empty string without a pending entry.
 * Stack text is independent; diagnostics retain pending entry without parsing their displayed text.
 */
const char *calc_display_input(calc_display_t *display);

/**
 * @brief Copy pending evaluation source, preserving explicitly inserted constant identities.
 * @param display Borrowed main-thread display.
 * @return Owned text released with string_free(), or NULL on allocation failure. No entry yields empty text.
 */
string_t *calc_display_source(calc_display_t *display);

/**
 * @brief Copy constant annotations for the underlying editable entry.
 * @param display Borrowed main-thread display.
 * @return Owned metadata released with string_free(), or NULL on allocation failure; no entry yields empty text.
 */
string_t *calc_display_annotations(calc_display_t *display);

/**
 * @brief Restore constant annotations over an editable entry without altering its text.
 * @param display Borrowed main-thread display. @param annotations Borrowed metadata, or NULL for none.
 * @return True on success; false for malformed ranges, unknown identities or allocation failure.
 */
bool calc_display_annotate(calc_display_t *display, const string_t *annotations);

/**
 * @brief Insert a symbol or numerical digits carrying an explicitly selected constant's identity.
 * @param display Borrowed main-thread display. @param text Borrowed visible symbol/digits. @param name Constant identity.
 * @return True on insertion and annotation; false on invalid input or allocation failure. No mathematics is evaluated.
 */
bool calc_display_insert_constant(calc_display_t *display, const char *text, const char *name);

/**
 * @brief Borrow the main display's text, excluding the independent stack pane.
 * @param display Borrowed state.
 * @return Borrowed UTF-8 text valid until mutation; an empty string for NULL/allocation failure.
 */
const char *calc_display_text(calc_display_t *display);

/**
 * @brief Replace the main display with an editable entry, preserving stack visibility.
 * @param display Borrowed state. @param input Borrowed UTF-8 text, never retained; at most CALC_INPUT_LIMIT bytes.
 * @return True on success; false for invalid/oversized input, leaving the current view intact.
 */
bool calc_display_set_input(calc_display_t *display, const char *input);

/**
 * @brief Show a complete result without making its presentation an arithmetic operand.
 * @param display Borrowed state. @param text Borrowed result text; NULL shows the initial zero placeholder.
 * @note The next entry replaces the result. Infix operator continuation uses ans, preserving the native value.
 */
void calc_display_show_result(calc_display_t *display, const char *text);

/**
 * @brief Show a controller's native answer using the shared compact component layout in either display mode.
 * @param display Borrowed main-thread display. @param calculator Borrowed controller; never changed or evaluated.
 * @param text Borrowed preformatted canonical presentation, copied immediately; NULL shows the initial zero placeholder.
 * @param presentation Presentation already used for text; DMS and percentages retain their preformatted output.
 * @return True after replacing the result; false for invalid input or allocation/formatting failure, preserving the view.
 * Real and imaginary components come from the native value, never from parsing text. The buffer has an italic
 * inline i. Short complex values share one line; longer values have separate component lines, and results
 * use GTK's native vertical centre alignment without added text margins or shrinking Ans. Canonical text
 * remains available for copying and session handling.
 */
bool calc_display_show_value(calc_display_t *display, const calc_t *calculator, const char *text,
                              calc_presentation_t presentation);

/**
 * @brief Show a diagnostic in the main display while retaining its previous input or answer view.
 * @param display Borrowed display, used on the GTK main thread.
 * @param message Borrowed UTF-8 diagnostic copied immediately; NULL or empty text is ignored.
 * @note Repeated errors retain the original view. New typing replaces the diagnostic; it never becomes an operand.
 * No calculator values change and no ownership passes to the caller.
 */
void calc_display_show_error(calc_display_t *display, const char *message);

/**
 * @brief Restore the entry or answer view retained beneath a diagnostic.
 * @param display Borrowed display, used on the GTK main thread; NULL is accepted.
 * @return True when a diagnostic was dismissed; false otherwise. The retained input is restored without arithmetic.
 */
bool calc_display_dismiss_error(calc_display_t *display);

/**
 * @brief Inspect whether the main display currently shows a diagnostic.
 * @param display Borrowed display; NULL is accepted.
 * @return True for a visible diagnostic; false for input, answers or NULL, independently of stack visibility.
 */
bool calc_display_showing_error(const calc_display_t *display);

/**
 * @brief Display an answer using a temporary presentation, without changing the controller's native value.
 * @param display Borrowed display. @param text Borrowed UTF-8 answer, copied immediately; NULL shows decimal zero.
 * @param presentation Valid decimal, fraction, percentage or DMS presentation.
 * @note Editing starts a decimal entry; showing or hiding the separate stack pane leaves this presentation intact.
 */
void calc_display_show_presentation(calc_display_t *display, const char *text, calc_presentation_t presentation);

/**
 * @brief Inspect the main display's active presentation, independently of stack visibility.
 * @param display Borrowed display.
 * @return Current presentation, or CALC_DECIMAL for an entry, diagnostic or NULL.
 */
calc_presentation_t calc_display_presentation(const calc_display_t *display);

/**
 * @brief Inspect whether the main display contains an editable entry, independently of stack visibility.
 * @param display Borrowed display.
 * @return True for an entry; false for an answer, diagnostic, initial zero or NULL.
 */
bool calc_display_editing(const calc_display_t *display);

/**
 * @brief Display a DMS rendering while retaining the underlying answer in the numerical controller.
 * @param display Borrowed display. @param text Borrowed DMS text, copied immediately; NULL is ignored.
 * @note Editing starts a fresh entry. Showing or hiding the stack pane does not change this presentation.
 */
void calc_display_show_dms(calc_display_t *display, const char *text);

/**
 * @brief Insert keypad text at the user's cursor/selection, replacing a displayed answer when appropriate.
 * @param display Borrowed state. @param text Borrowed UTF-8 insertion, never retained.
 * @return True on insertion; false on invalid input or a CALC_INPUT_LIMIT entry limit violation.
 */
bool calc_display_insert(calc_display_t *display, const char *text);

/**
 * @brief Insert an Infix function call or literal operator syntax at the cursor or selection.
 * @param display Borrowed main-thread display; NULL is rejected.
 * @param operation Borrowed nonempty catalogue name or operator spelling, never retained.
 * @param argument_count Requested arity; zero closes the empty call, otherwise the argument list remains open.
 * @return True after insertion; false for invalid input, allocation failure or the entry-size limit.
 * Named functions open a new entry after an answer and never consume earlier input implicitly. Square and
 * factorial keys insert ^2 and !; neg inserts - or toggles a scientific exponent sign. Operators continue
 * from ans after a result. Existing text and constant annotations outside the selection are preserved.
 */
bool calc_display_insert_operation(calc_display_t *display, const char *operation, unsigned argument_count);

/**
 * @brief Insert a numerical literal at the cursor or selection, adding multiplication beside adjacent operands.
 * @param display Borrowed Infix display. @param text Borrowed numerical literal, never retained.
 * @return True on insertion; false for invalid input, allocation failure or exceeding CALC_INPUT_LIMIT bytes.
 * @note Replaces a displayed result or selected text. Adjacent digits are kept as separate operands rather than joined.
 */
bool calc_display_insert_number(calc_display_t *display, const char *text);

/**
 * @brief Start a scientific-notation exponent at the cursor without evaluating the pending number.
 * @param display Borrowed display, used only on the GTK main thread.
 * @return True after inserting e following a decimal mantissa, or 1e for an empty entry or answer view.
 * False for NULL, a selection, an unsuitable token, an existing exponent or exceeding CALC_INPUT_LIMIT;
 * rejected edits preserve the pending text and stored calculator operands. No allocation is returned.
 */
bool calc_display_insert_exponent(calc_display_t *display);

/**
 * @brief Toggle the sign of the scientific exponent containing the entry cursor.
 * @param display Borrowed display, used only on the GTK main thread.
 * @return True when the cursor is in an exponent and the key is handled, including a size-limit rejection
 * signalled with the widget's error bell. False for NULL, a selection, an answer view or a cursor outside
 * an exponent, allowing the caller to perform ordinary numerical negation. Stored operands are never changed.
 */
bool calc_display_toggle_exponent_sign(calc_display_t *display);

/**
 * @brief Select entry semantics and temporarily hide the stack pane in Infix without disabling its preference.
 * @param display Borrowed main-thread state; NULL is accepted. @param infix True for Infix entry.
 */
void calc_display_set_infix(calc_display_t *display, bool infix);

/** @brief Inspect whether an answer/zero placeholder is shown. @param display Borrowed state. @return True for a result view. */
bool calc_display_showing_result(const calc_display_t *display);

/**
 * @brief Inspect whether the main display shows DMS, independently of the stack pane.
 * @param display Borrowed display.
 * @return True for an active DMS presentation; false for ordinary results, input or NULL.
 */
bool calc_display_showing_dms(const calc_display_t *display);

/**
 * @brief Enable and refresh the register grid, preserving the pending entry and its selection.
 * @param display Borrowed main-thread state; NULL is accepted.
 * @param calculator Borrowed controller, used exclusively while its committed operands are formatted.
 * @return True after replacing the register grid; false for invalid input or formatting/allocation failure,
 * preserving the previous grid. The pending entry and numerical operands are unchanged.
 * @note The grid appears in RPN and remains enabled but hidden in Infix. Values are formatted natively,
 * without parsing display text. Call only on the GTK main thread; nothing is retained from the controller.
 */
bool calc_display_show_stack(calc_display_t *display, const calc_t *calculator);

/** @brief Disable the stack pane without changing entry/result. @param display Borrowed state; NULL is accepted. */
void calc_display_hide_stack(calc_display_t *display);

/**
 * @brief Inspect actual stack-pane visibility, independently of the main display's mode.
 * @param display Borrowed state; NULL is accepted. @return True when enabled in RPN, otherwise false.
 */
bool calc_display_showing_stack(const calc_display_t *display);

#endif
