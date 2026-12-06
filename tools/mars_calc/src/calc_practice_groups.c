/**
 * @file calc_practice_groups.c
 * @brief Logical teaching stages over the original calculator practice key sequences.
 *
 * Help and its executable guide checks share these consecutive, directly indexed ranges. Each stage
 * describes a mathematical subexpression or a final operation; no key is inserted, repeated or removed.
 * Separate Infix and RPN boundaries respect their different entry rules. Angle-dependent endpoints
 * keep the complete RAD or DEG angle input together without parsing captions or executing a calculation.
 */
#include <stddef.h>

#define MARS_SHARED_CALC_INTERNAL_ACCESS
#include "calc_tutorial_internal.h"

typedef struct {
    const char *title;
    size_t end[2]; /* Exclusive key endpoint in RAD, DEG order. */
} calc_practice_boundary_t;

typedef struct {
    const calc_practice_boundary_t *boundaries;
    size_t count;
} calc_practice_group_plan_t;

static const calc_practice_boundary_t rpn_logs[] = {
    {"Start a fresh calculation", {1, 1}},
    {"Form ln(e³)", {5, 5}},
    {"Add log₁₀(1000)", {11, 11}},
    {"Divide the sum by 2", {13, 13}},
};
static const calc_practice_boundary_t infix_logs[] = {
    {"Start a fresh calculation", {1, 1}},
    {"Begin the numerator with ln(e³)", {7, 7}},
    {"Add log₁₀(1000) and close the numerator", {15, 15}},
    {"Divide by 2", {17, 17}},
    {"Evaluate", {18, 18}},
};
static const calc_practice_boundary_t rpn_reuse[] = {
    {"Start a fresh calculation", {1, 1}},
    {"Form x = 2 + 3", {5, 5}},
    {"Keep x and form x³", {10, 10}},
    {"Form 2x² − x above x³", {17, 17}},
    {"Subtract to finish the polynomial", {18, 18}},
};
static const calc_practice_boundary_t infix_reuse[] = {
    {"Start a fresh calculation", {1, 1}},
    {"Cube the argument (2 + 3)", {8, 8}},
    {"Subtract twice the squared argument", {17, 17}},
    {"Add the argument once more", {23, 23}},
    {"Evaluate", {24, 24}},
};
static const calc_practice_boundary_t rpn_conjugates[] = {
    {"Start a fresh calculation", {1, 1}},
    {"Form the first factor, 3 + 2i", {8, 8}},
    {"Form the second factor, 3 − 2i", {15, 15}},
    {"Multiply the two factors", {16, 16}},
};
static const calc_practice_boundary_t infix_conjugates[] = {
    {"Start a fresh calculation", {1, 1}},
    {"Enter the first factor, (3 + 2i)", {8, 8}},
    {"Multiply by the second factor, (3 − 2i)", {16, 16}},
    {"Evaluate", {17, 17}},
};
static const calc_practice_boundary_t rpn_quotient[] = {
    {"Start a fresh calculation", {1, 1}},
    {"Form the numerator, 1 + 2i", {8, 8}},
    {"Form the denominator, 1 − 2i", {15, 15}},
    {"Divide Y by X", {16, 16}},
};
static const calc_practice_boundary_t infix_quotient[] = {
    {"Start a fresh calculation", {1, 1}},
    {"Enter the numerator, (1 + 2i)", {8, 8}},
    {"Divide by the denominator, (1 − 2i)", {16, 16}},
    {"Evaluate", {17, 17}},
};
static const calc_practice_boundary_t rpn_branches[] = {
    {"Start a fresh calculation", {1, 1}},
    {"Begin the numerator with √(9² + 40²)", {8, 8}},
    {"Add ln(e³)", {13, 13}},
    {"Add 3 + 2i to complete the numerator", {21, 21}},
    {"Begin the denominator with √(5² + 12²)", {28, 28}},
    {"Subtract log₁₀(100) to complete the denominator", {33, 33}},
    {"Divide Y by X", {34, 34}},
};
static const calc_practice_boundary_t infix_branches[] = {
    {"Start a fresh calculation", {1, 1}},
    {"Begin the numerator with √(9² + 40²)", {10, 10}},
    {"Add ln(e³)", {16, 16}},
    {"Add (3 + 2i) and close the numerator", {25, 25}},
    {"Divide by a denominator beginning with √(5² + 12²)", {35, 35}},
    {"Subtract log₁₀(100) and close the denominator", {42, 42}},
    {"Evaluate", {43, 43}},
};
static const calc_practice_boundary_t rpn_powers[] = {
    {"Start a fresh calculation", {1, 1}},
    {"Cube 2 + 3i", {10, 10}},
    {"Add (1 − 2i)² to complete the numerator", {19, 19}},
    {"Form the denominator (2 − i)(1 + i)", {28, 28}},
    {"Divide Y by X", {29, 29}},
};
static const calc_practice_boundary_t infix_powers[] = {
    {"Start a fresh calculation", {1, 1}},
    {"Begin the numerator with (2 + 3i)³", {11, 11}},
    {"Add (1 − 2i)² and close the numerator", {21, 21}},
    {"Divide by the denominator (2 − i)(1 + i)", {35, 35}},
    {"Evaluate", {36, 36}},
};
static const calc_practice_boundary_t rpn_mixed[] = {
    {"Start a fresh calculation", {1, 1}},
    {"Cube 2 + 3i", {10, 10}},
    {"Form √(5² + 12²) above the cubed value", {17, 17}},
    {"Multiply by the sine term and add to complete the numerator", {23, 22}},
    {"Form the denominator (1 − i)(2 + i)", {32, 31}},
    {"Divide Y by X", {33, 32}},
    {"Add ln(e³) to finish", {38, 37}},
};
static const calc_practice_boundary_t infix_mixed[] = {
    {"Start a fresh calculation", {1, 1}},
    {"Begin the numerator with (2 + 3i)³", {11, 11}},
    {"Add a term beginning with √(5² + 12²)", {20, 20}},
    {"Multiply that root by the sine term and close the numerator", {27, 26}},
    {"Divide by the denominator (1 − i)(2 + i)", {41, 40}},
    {"Add ln(e³)", {47, 46}},
    {"Evaluate", {48, 47}},
};
static const calc_practice_boundary_t rpn_final[] = {
    {"Start a fresh calculation", {1, 1}},
    {"Cube 2 + 3i", {10, 10}},
    {"Add (1 − 2i)² to form the inner numerator", {19, 19}},
    {"Divide by (2 − i)(1 + i) to obtain the inner quotient", {29, 29}},
    {"Add the logarithm term to complete the outer numerator", {40, 40}},
    {"Begin the outer denominator with √(5² + 12²)", {47, 47}},
    {"Divide the root by the sine term", {52, 51}},
    {"Add log₁₀(1000) to complete the outer denominator", {58, 57}},
    {"Divide Y by X to finish", {59, 58}},
};
static const calc_practice_boundary_t infix_final[] = {
    {"Start a fresh calculation", {1, 1}},
    {"Begin the inner numerator with (2 + 3i)³", {12, 12}},
    {"Add (1 − 2i)² and close the inner numerator", {22, 22}},
    {"Divide by the inner denominator (2 − i)(1 + i)", {36, 36}},
    {"Add the logarithm term and close the outer numerator", {50, 50}},
    {"Divide by an outer denominator beginning with √(5² + 12²)", {60, 60}},
    {"Divide that root by the sine term", {66, 65}},
    {"Add log₁₀(1000) and close the outer denominator", {74, 73}},
    {"Evaluate", {75, 74}},
};

static const calc_practice_group_plan_t plans[][2] = {
    [0] = {{infix_logs, 5},       {rpn_logs, 4}},
    [1] = {{infix_reuse, 5},      {rpn_reuse, 5}},
    [2] = {{infix_conjugates, 4}, {rpn_conjugates, 4}},
    [3] = {{infix_quotient, 4},   {rpn_quotient, 4}},
    [4] = {{infix_branches, 7},   {rpn_branches, 7}},
    [5] = {{infix_powers, 5},     {rpn_powers, 5}},
    [6] = {{infix_mixed, 7},      {rpn_mixed, 7}},
    [7] = {{infix_final, 9},      {rpn_final, 9}},
};

/* Short exercises retain a single sequence; longer ones use the authored mathematical stages. */
size_t calc_practice_group_count(size_t index, bool rpn)
{
    if (index >= calc_practice_count()) return 0;
    return index < 4 ? 1 : index - 4 < sizeof plans / sizeof *plans ? plans[index - 4][rpn].count : 0;
}

/* Return a borrowed title and a consecutive range over the existing keys, without copying them. */
bool calc_practice_group_at(size_t index, bool rpn, bool degrees, size_t position, calc_practice_group_t *group)
{
    if (!group) return false;
    *group = (calc_practice_group_t){0};
    if (position >= calc_practice_group_count(index, rpn)) return false;
    if (index < 4) {
        group->count = rpn ? calc_practice_at(index, degrees)->count : calc_practice_infix_key_count(index, degrees);
        return true;
    }
    const calc_practice_boundary_t *boundaries = plans[index - 4][rpn].boundaries;
    group->title = boundaries[position].title;
    group->first = position ? boundaries[position - 1].end[degrees] : 0;
    group->count = boundaries[position].end[degrees] - group->first;
    return true;
}
