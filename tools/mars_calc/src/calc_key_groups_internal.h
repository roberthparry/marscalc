/**
 * @file calc_key_groups_internal.h
 * @brief Private native keypad groups for stack controls and related scientific functions.
 *
 * Shares borrowed widget roles with the responsive keypad. Stack placement uses fixed relative coordinates;
 * mathematical groups choose connected free cells near their original function. These helpers change only
 * grid positions, allocate no widgets and never evaluate or reinterpret calculator input. Use on the GTK thread.
 */
#if !defined(MARS_CALC_INTERNAL_ACCESS) && \
    (!defined(__INTELLISENSE__) || !defined(__INCLUDE_LEVEL__) || __INCLUDE_LEVEL__ > 0)
#error "Define MARS_CALC_INTERNAL_ACCESS immediately before including calc_key_groups_internal.h"
#endif
#ifndef MARS_CALC_KEY_GROUPS_INTERNAL_H
#define MARS_CALC_KEY_GROUPS_INTERNAL_H

#include <stdbool.h>
#include <gtk/gtk.h>

#define MARS_SHARED_CALC_INTERNAL_ACCESS
#include "calc_layout_internal.h"

/** @brief Borrowed permanent keypad roles, valid until their owning grid is released. */
typedef struct {
    GtkWidget *stack[6]; /**< Swap, Drop, Roll down, Roll up, Stack and Dup/ans, in that order. */
    GtkWidget *memory[2]; /**< Memory store and recall. */
    GtkWidget *clear; /**< All-clear action. */
    GtkWidget *copy; /**< Copy action. */
    GtkWidget *square_root; /**< Permanent square-root operation. */
    GtkWidget *exponential; /**< Permanent natural exponential operation. */
} calc_key_groups_t;

/**
 * @brief Capture permanent roles before any responsive or mode-specific repositioning.
 * @param grid Borrowed original six-column, eight-row calculator grid.
 * @param stack_inspect Borrowed Stack toggle, sharing its original cell with the Infix backspace button.
 * @param groups Required output receiving borrowed widget pointers; nothing is allocated or transferred.
 * @note Call once after constructing all permanent keys, on the GTK main thread. The grid must have its standard keys.
 */
void calc_key_groups_init(GtkGrid *grid, GtkWidget *stack_inspect, calc_key_groups_t *groups);

/**
 * @brief Arrange all six stack controls together in RPN mode, with adjacent memory and clear/copy pairs.
 * @param grid Borrowed calculator grid. @param groups Borrowed roles initialised by calc_key_groups_init().
 * @param plan Current left-column and upper-row additions. @param rpn True to apply the RPN arrangement.
 * @note Infix placement is unchanged; callers first restore permanent positions. No ownership or numeric state changes.
 */
void calc_key_groups_stack(GtkGrid *grid, const calc_key_groups_t *groups, calc_keypad_plan_t plan, bool rpn);

/**
 * @brief Place initial root and exponential families in adjacent free cells, preferring their permanent anchors.
 * @param grid Borrowed calculator grid. @param groups Borrowed permanent roles.
 * @param shortcuts Borrowed array containing pow10, cbrt and root buttons at indices zero, one and two.
 * @param available Input cell mask covering extra cells and vacated permanent function/constant cells.
 * @param occupied Input/output reservation mask; the five placed keys reserve their cells on return.
 * @param columns Active grid columns, at most ten. @param rows Active rows, at most thirteen.
 * @note Call only for an expanded supported layout after reserving the constants group. Supported layouts must
 * contain connected free cells for these families; violation is an internal assertion failure. No allocation,
 * callbacks, ownership transfer or mathematical evaluation occurs. Use on the GTK main thread.
 */
void calc_key_groups_functions(GtkGrid *grid, const calc_key_groups_t *groups, GtkWidget *const shortcuts[],
                               const bool available[CALC_KEYPAD_MAX_ROWS][CALC_KEYPAD_MAX_COLUMNS],
                               bool occupied[CALC_KEYPAD_MAX_ROWS][CALC_KEYPAD_MAX_COLUMNS],
                               unsigned columns, unsigned rows);

/**
 * @brief Fix the nth-root position and arrange remaining scientific keys in ordered mathematical families.
 * @param grid Borrowed fully populated calculator grid with all current keys already positioned.
 * @param groups Borrowed permanent roles. @param shortcuts Borrowed function-only array indexed by
 * calc_keypad_shortcut(), including hidden keys. No constant buttons occur in this array.
 * @param plan Current left-column and upper-row additions.
 * @note The nth-root key takes the original square-root cell below the power key. Remaining exchanges affect
 * scientific keys only, preserving constants, stack controls, numeric/arithmetic keys and the exponential pair.
 * Cube root remains within two cells of square root. When the expanded utility position fits, Copy moves beside
 * the stack controls. Adjacent vertical root and component pairs become sqrt/cbrt above Re/Im by exchanging
 * square root with Re, then Im with Re. These exchanges preserve the surrounding scientific cells.
 * Copy's former position becomes a scientific cell. A bounded geometry planner groups all
 * other visible scientific keys. If no family plan fits, the pre-existing scientific
 * positions are retained with a diagnostic. No widgets are allocated and no callbacks or ownership changes occur.
 * Use on the GTK thread; successful family plans are cached by geometry and cell mask.
 */
void calc_key_groups_order(GtkGrid *grid, const calc_key_groups_t *groups, GtkWidget *const shortcuts[],
                           calc_keypad_plan_t plan);

#endif
