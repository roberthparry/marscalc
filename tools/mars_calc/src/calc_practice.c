/**
 * @file calc_practice.c
 * @brief Graded calculator exercises, exact answers and suggested RPN and Infix keypad sequences.
 *
 * The offline Help page and executable README checks consume these same immutable records. Exercises
 * progress from arithmetic and elementary functions through stack reuse to nested complex calculations.
 * DEG and RAD variants retain the same mathematical answers. Reading the records performs no evaluation;
 * each key is a direct index into a compact vocabulary, with no runtime hashing or text parsing.
 */
#include <stddef.h>

#define MARS_SHARED_CALC_INTERNAL_ACCESS
#include "calc_tutorial_internal.h"

/* Practice sequences share a compact, directly indexed key vocabulary; no displayed text is parsed to dispatch. */
typedef enum {
    PRACTICE_0, PRACTICE_1, PRACTICE_2, PRACTICE_3, PRACTICE_4,
    PRACTICE_5, PRACTICE_6, PRACTICE_7, PRACTICE_8, PRACTICE_9,
    PRACTICE_AC, PRACTICE_ENTER, PRACTICE_ADD, PRACTICE_SUB, PRACTICE_MUL, PRACTICE_DIV,
    PRACTICE_SQUARE, PRACTICE_SQRT, PRACTICE_I, PRACTICE_PI, PRACTICE_E,
    PRACTICE_SIN, PRACTICE_COS, PRACTICE_LN, PRACTICE_LOG, PRACTICE_POWER, PRACTICE_DUP, PRACTICE_SWAP,
    PRACTICE_OPEN, PRACTICE_CLOSE, PRACTICE_EQUAL, PRACTICE_INFIX_POWER
} calc_practice_key_id_t;

static const calc_practice_key_t practice_keys[] = {
    [PRACTICE_0]           = {"0",       "numeric",              CALC_TUTORIAL_DIGIT,      "0",       "0"},
    [PRACTICE_1]           = {"1",       "numeric",              CALC_TUTORIAL_DIGIT,      "1",       "1"},
    [PRACTICE_2]           = {"2",       "numeric",              CALC_TUTORIAL_DIGIT,      "2",       "2"},
    [PRACTICE_3]           = {"3",       "numeric",              CALC_TUTORIAL_DIGIT,      "3",       "3"},
    [PRACTICE_4]           = {"4",       "numeric",              CALC_TUTORIAL_DIGIT,      "4",       "4"},
    [PRACTICE_5]           = {"5",       "numeric",              CALC_TUTORIAL_DIGIT,      "5",       "5"},
    [PRACTICE_6]           = {"6",       "numeric",              CALC_TUTORIAL_DIGIT,      "6",       "6"},
    [PRACTICE_7]           = {"7",       "numeric",              CALC_TUTORIAL_DIGIT,      "7",       "7"},
    [PRACTICE_8]           = {"8",       "numeric",              CALC_TUTORIAL_DIGIT,      "8",       "8"},
    [PRACTICE_9]           = {"9",       "numeric",              CALC_TUTORIAL_DIGIT,      "9",       "9"},
    [PRACTICE_AC]          = {"AC",      "clear-control",        CALC_TUTORIAL_CLEAR,      "clear",   ""},
    [PRACTICE_ENTER]       = {"Enter↑",  "operator",             CALC_TUTORIAL_ENTER,      "enter",   NULL},
    [PRACTICE_ADD]         = {"+",       "operator",             CALC_TUTORIAL_OPERATION,  "+",       "+"},
    [PRACTICE_SUB]         = {"−",       "operator",             CALC_TUTORIAL_OPERATION,  "-",       "-"},
    [PRACTICE_MUL]         = {"×",       "operator",             CALC_TUTORIAL_OPERATION,  "*",       "*"},
    [PRACTICE_DIV]         = {"÷",       "operator",             CALC_TUTORIAL_OPERATION,  "/",       "/"},
    [PRACTICE_SQUARE]      = {"x²",      "function",             CALC_TUTORIAL_OPERATION,  "square",  "^2"},
    [PRACTICE_SQRT]        = {"√x",      "function",             CALC_TUTORIAL_OPERATION,  "sqrt",    "sqrt("},
    [PRACTICE_I]           = {"i",       "digit",                CALC_TUTORIAL_CONSTANT,   "i",       "i"},
    [PRACTICE_PI]          = {"π",       "pi-symbol",            CALC_TUTORIAL_CONSTANT,   "pi",      "π"},
    [PRACTICE_E]           = {"e",       "digit",                CALC_TUTORIAL_CONSTANT,   "e",       "e"},
    [PRACTICE_SIN]         = {"sin",     "function",             CALC_TUTORIAL_OPERATION,  "sin",     "sin("},
    [PRACTICE_COS]         = {"cos",     "function",             CALC_TUTORIAL_OPERATION,  "cos",     "cos("},
    [PRACTICE_LN]          = {"ln",      "function",             CALC_TUTORIAL_OPERATION,  "ln",      "ln("},
    [PRACTICE_LOG]         = {"log",     "function",             CALC_TUTORIAL_OPERATION,  "log",     "log("},
    [PRACTICE_POWER]       = {"yˣ",      "operator",             CALC_TUTORIAL_OPERATION,  "^",       "^"},
    [PRACTICE_DUP]         = {"Dup",     "stack-control",        CALC_TUTORIAL_CONTROL,    "dup",     NULL},
    [PRACTICE_SWAP]        = {"Swap",    "stack-control",        CALC_TUTORIAL_CONTROL,    "swap",    NULL},
    [PRACTICE_OPEN]        = {"(",       "digit",                CALC_TUTORIAL_DIGIT,      "(",       "("},
    [PRACTICE_CLOSE]       = {")",       "digit",                CALC_TUTORIAL_DIGIT,      ")",       ")"},
    [PRACTICE_EQUAL]       = {"=",       "operator",             CALC_TUTORIAL_ENTER,      "enter",   ""},
    [PRACTICE_INFIX_POWER] = {"xʸ",      "operator",             CALC_TUTORIAL_OPERATION,  "^",       "^"},
};

static const unsigned char practice_brackets[] = {
    PRACTICE_AC, PRACTICE_7, PRACTICE_ENTER, PRACTICE_5, PRACTICE_ADD,
    PRACTICE_9, PRACTICE_ENTER, PRACTICE_4, PRACTICE_SUB, PRACTICE_MUL
};
static const unsigned char practice_order[] = {
    PRACTICE_AC, PRACTICE_1, PRACTICE_8, PRACTICE_ENTER, PRACTICE_7, PRACTICE_ENTER,
    PRACTICE_4, PRACTICE_SUB, PRACTICE_DIV
};
static const unsigned char practice_triangle[] = {
    PRACTICE_AC, PRACTICE_9, PRACTICE_SQUARE, PRACTICE_4, PRACTICE_0,
    PRACTICE_SQUARE, PRACTICE_ADD, PRACTICE_SQRT
};
static const unsigned char practice_reuse[] = {
    PRACTICE_AC, PRACTICE_2, PRACTICE_ENTER, PRACTICE_3, PRACTICE_ADD,
    PRACTICE_DUP, PRACTICE_DUP, PRACTICE_SQUARE, PRACTICE_SWAP, PRACTICE_MUL, PRACTICE_SWAP,
    PRACTICE_DUP, PRACTICE_SQUARE, PRACTICE_2, PRACTICE_MUL, PRACTICE_SWAP, PRACTICE_SUB, PRACTICE_SUB
};
static const unsigned char practice_conjugates[] = {
    PRACTICE_AC, PRACTICE_3, PRACTICE_ENTER, PRACTICE_2, PRACTICE_ENTER, PRACTICE_I,
    PRACTICE_MUL, PRACTICE_ADD, PRACTICE_3, PRACTICE_ENTER, PRACTICE_2, PRACTICE_ENTER,
    PRACTICE_I, PRACTICE_MUL, PRACTICE_SUB, PRACTICE_MUL
};
static const unsigned char practice_degrees[] = {
    PRACTICE_AC, PRACTICE_3, PRACTICE_0, PRACTICE_SIN,
    PRACTICE_6, PRACTICE_0, PRACTICE_COS, PRACTICE_ADD
};
static const unsigned char practice_radians[] = {
    PRACTICE_AC, PRACTICE_PI, PRACTICE_6, PRACTICE_DIV, PRACTICE_SIN,
    PRACTICE_PI, PRACTICE_3, PRACTICE_DIV, PRACTICE_COS, PRACTICE_ADD
};
static const unsigned char practice_logs[] = {
    PRACTICE_AC, PRACTICE_E, PRACTICE_3, PRACTICE_POWER, PRACTICE_LN,
    PRACTICE_1, PRACTICE_0, PRACTICE_0, PRACTICE_0, PRACTICE_LOG, PRACTICE_ADD,
    PRACTICE_2, PRACTICE_DIV
};
static const unsigned char practice_quotient[] = {
    PRACTICE_AC, PRACTICE_1, PRACTICE_ENTER, PRACTICE_2, PRACTICE_ENTER, PRACTICE_I,
    PRACTICE_MUL, PRACTICE_ADD, PRACTICE_1, PRACTICE_ENTER, PRACTICE_2, PRACTICE_ENTER,
    PRACTICE_I, PRACTICE_MUL, PRACTICE_SUB, PRACTICE_DIV
};

static const unsigned char practice_real_branches[] = {
    PRACTICE_AC, PRACTICE_9, PRACTICE_SQUARE, PRACTICE_4, PRACTICE_0, PRACTICE_SQUARE, PRACTICE_ADD, PRACTICE_SQRT,
    PRACTICE_E, PRACTICE_3, PRACTICE_POWER, PRACTICE_LN, PRACTICE_ADD,
    PRACTICE_3, PRACTICE_ENTER, PRACTICE_2, PRACTICE_ENTER, PRACTICE_I, PRACTICE_MUL, PRACTICE_ADD, PRACTICE_ADD,
    PRACTICE_5, PRACTICE_SQUARE, PRACTICE_1, PRACTICE_2, PRACTICE_SQUARE, PRACTICE_ADD, PRACTICE_SQRT,
    PRACTICE_1, PRACTICE_0, PRACTICE_0, PRACTICE_LOG, PRACTICE_SUB, PRACTICE_DIV
};

static const unsigned char practice_complex_powers[] = {
    PRACTICE_AC, PRACTICE_2, PRACTICE_ENTER, PRACTICE_3, PRACTICE_ENTER, PRACTICE_I, PRACTICE_MUL, PRACTICE_ADD,
    PRACTICE_3, PRACTICE_POWER, PRACTICE_1, PRACTICE_ENTER, PRACTICE_2, PRACTICE_ENTER, PRACTICE_I,
    PRACTICE_MUL, PRACTICE_SUB, PRACTICE_SQUARE, PRACTICE_ADD,
    PRACTICE_2, PRACTICE_ENTER, PRACTICE_I, PRACTICE_SUB,
    PRACTICE_1, PRACTICE_ENTER, PRACTICE_I, PRACTICE_ADD, PRACTICE_MUL, PRACTICE_DIV
};

static const unsigned char practice_mixed_degrees[] = {
    PRACTICE_AC, PRACTICE_2, PRACTICE_ENTER, PRACTICE_3, PRACTICE_ENTER, PRACTICE_I, PRACTICE_MUL, PRACTICE_ADD,
    PRACTICE_3, PRACTICE_POWER,
    PRACTICE_5, PRACTICE_SQUARE, PRACTICE_1, PRACTICE_2, PRACTICE_SQUARE, PRACTICE_ADD, PRACTICE_SQRT,
    PRACTICE_3, PRACTICE_0, PRACTICE_SIN, PRACTICE_MUL, PRACTICE_ADD,
    PRACTICE_1, PRACTICE_ENTER, PRACTICE_I, PRACTICE_SUB,
    PRACTICE_2, PRACTICE_ENTER, PRACTICE_I, PRACTICE_ADD, PRACTICE_MUL, PRACTICE_DIV,
    PRACTICE_E, PRACTICE_3, PRACTICE_POWER, PRACTICE_LN, PRACTICE_ADD
};

static const unsigned char practice_mixed_radians[] = {
    PRACTICE_AC, PRACTICE_2, PRACTICE_ENTER, PRACTICE_3, PRACTICE_ENTER, PRACTICE_I, PRACTICE_MUL, PRACTICE_ADD,
    PRACTICE_3, PRACTICE_POWER,
    PRACTICE_5, PRACTICE_SQUARE, PRACTICE_1, PRACTICE_2, PRACTICE_SQUARE, PRACTICE_ADD, PRACTICE_SQRT,
    PRACTICE_PI, PRACTICE_6, PRACTICE_DIV, PRACTICE_SIN, PRACTICE_MUL, PRACTICE_ADD,
    PRACTICE_1, PRACTICE_ENTER, PRACTICE_I, PRACTICE_SUB,
    PRACTICE_2, PRACTICE_ENTER, PRACTICE_I, PRACTICE_ADD, PRACTICE_MUL, PRACTICE_DIV,
    PRACTICE_E, PRACTICE_3, PRACTICE_POWER, PRACTICE_LN, PRACTICE_ADD
};

static const unsigned char practice_final_degrees[] = {
    PRACTICE_AC, PRACTICE_2, PRACTICE_ENTER, PRACTICE_3, PRACTICE_ENTER, PRACTICE_I, PRACTICE_MUL, PRACTICE_ADD,
    PRACTICE_3, PRACTICE_POWER, PRACTICE_1, PRACTICE_ENTER, PRACTICE_2, PRACTICE_ENTER, PRACTICE_I,
    PRACTICE_MUL, PRACTICE_SUB, PRACTICE_SQUARE, PRACTICE_ADD,
    PRACTICE_2, PRACTICE_ENTER, PRACTICE_I, PRACTICE_SUB,
    PRACTICE_1, PRACTICE_ENTER, PRACTICE_I, PRACTICE_ADD, PRACTICE_MUL, PRACTICE_DIV,
    PRACTICE_E, PRACTICE_9, PRACTICE_SQUARE, PRACTICE_4, PRACTICE_0, PRACTICE_SQUARE, PRACTICE_ADD,
    PRACTICE_SQRT, PRACTICE_POWER, PRACTICE_LN, PRACTICE_ADD,
    PRACTICE_5, PRACTICE_SQUARE, PRACTICE_1, PRACTICE_2, PRACTICE_SQUARE, PRACTICE_ADD, PRACTICE_SQRT,
    PRACTICE_3, PRACTICE_0, PRACTICE_SIN, PRACTICE_DIV,
    PRACTICE_1, PRACTICE_0, PRACTICE_0, PRACTICE_0, PRACTICE_LOG, PRACTICE_ADD, PRACTICE_DIV
};

static const unsigned char practice_final_radians[] = {
    PRACTICE_AC, PRACTICE_2, PRACTICE_ENTER, PRACTICE_3, PRACTICE_ENTER, PRACTICE_I, PRACTICE_MUL, PRACTICE_ADD,
    PRACTICE_3, PRACTICE_POWER, PRACTICE_1, PRACTICE_ENTER, PRACTICE_2, PRACTICE_ENTER, PRACTICE_I,
    PRACTICE_MUL, PRACTICE_SUB, PRACTICE_SQUARE, PRACTICE_ADD,
    PRACTICE_2, PRACTICE_ENTER, PRACTICE_I, PRACTICE_SUB,
    PRACTICE_1, PRACTICE_ENTER, PRACTICE_I, PRACTICE_ADD, PRACTICE_MUL, PRACTICE_DIV,
    PRACTICE_E, PRACTICE_9, PRACTICE_SQUARE, PRACTICE_4, PRACTICE_0, PRACTICE_SQUARE, PRACTICE_ADD,
    PRACTICE_SQRT, PRACTICE_POWER, PRACTICE_LN, PRACTICE_ADD,
    PRACTICE_5, PRACTICE_SQUARE, PRACTICE_1, PRACTICE_2, PRACTICE_SQUARE, PRACTICE_ADD, PRACTICE_SQRT,
    PRACTICE_PI, PRACTICE_6, PRACTICE_DIV, PRACTICE_SIN, PRACTICE_DIV,
    PRACTICE_1, PRACTICE_0, PRACTICE_0, PRACTICE_0, PRACTICE_LOG, PRACTICE_ADD, PRACTICE_DIV
};

/* Authored Infix button presses: function keys include their opening parenthesis. */
static const unsigned char infix_order[] = {
    PRACTICE_AC, PRACTICE_1, PRACTICE_8, PRACTICE_DIV, PRACTICE_OPEN, PRACTICE_7, PRACTICE_SUB, PRACTICE_4,
    PRACTICE_CLOSE, PRACTICE_EQUAL,
};
static const unsigned char infix_brackets[] = {
    PRACTICE_AC, PRACTICE_OPEN, PRACTICE_7, PRACTICE_ADD, PRACTICE_5, PRACTICE_CLOSE, PRACTICE_MUL, PRACTICE_OPEN,
    PRACTICE_9, PRACTICE_SUB, PRACTICE_4, PRACTICE_CLOSE, PRACTICE_EQUAL,
};
static const unsigned char infix_triangle[] = {
    PRACTICE_AC, PRACTICE_SQRT, PRACTICE_9, PRACTICE_SQUARE, PRACTICE_ADD, PRACTICE_4, PRACTICE_0, PRACTICE_SQUARE,
    PRACTICE_CLOSE, PRACTICE_EQUAL,
};
static const unsigned char infix_degrees[] = {
    PRACTICE_AC, PRACTICE_SIN, PRACTICE_3, PRACTICE_0, PRACTICE_CLOSE, PRACTICE_ADD, PRACTICE_COS, PRACTICE_6,
    PRACTICE_0, PRACTICE_CLOSE, PRACTICE_EQUAL,
};
static const unsigned char infix_logs[] = {
    PRACTICE_AC, PRACTICE_OPEN, PRACTICE_LN, PRACTICE_E, PRACTICE_INFIX_POWER, PRACTICE_3, PRACTICE_CLOSE,
    PRACTICE_ADD, PRACTICE_LOG, PRACTICE_1, PRACTICE_0, PRACTICE_0, PRACTICE_0, PRACTICE_CLOSE, PRACTICE_CLOSE,
    PRACTICE_DIV, PRACTICE_2, PRACTICE_EQUAL,
};
static const unsigned char infix_reuse[] = {
    PRACTICE_AC, PRACTICE_OPEN, PRACTICE_2, PRACTICE_ADD, PRACTICE_3, PRACTICE_CLOSE, PRACTICE_INFIX_POWER,
    PRACTICE_3, PRACTICE_SUB, PRACTICE_2, PRACTICE_MUL, PRACTICE_OPEN, PRACTICE_2, PRACTICE_ADD, PRACTICE_3,
    PRACTICE_CLOSE, PRACTICE_SQUARE, PRACTICE_ADD, PRACTICE_OPEN, PRACTICE_2, PRACTICE_ADD, PRACTICE_3,
    PRACTICE_CLOSE, PRACTICE_EQUAL,
};
static const unsigned char infix_conjugates[] = {
    PRACTICE_AC, PRACTICE_OPEN, PRACTICE_3, PRACTICE_ADD, PRACTICE_2, PRACTICE_MUL, PRACTICE_I, PRACTICE_CLOSE,
    PRACTICE_MUL, PRACTICE_OPEN, PRACTICE_3, PRACTICE_SUB, PRACTICE_2, PRACTICE_MUL, PRACTICE_I, PRACTICE_CLOSE,
    PRACTICE_EQUAL,
};
static const unsigned char infix_quotient[] = {
    PRACTICE_AC, PRACTICE_OPEN, PRACTICE_1, PRACTICE_ADD, PRACTICE_2, PRACTICE_MUL, PRACTICE_I, PRACTICE_CLOSE,
    PRACTICE_DIV, PRACTICE_OPEN, PRACTICE_1, PRACTICE_SUB, PRACTICE_2, PRACTICE_MUL, PRACTICE_I, PRACTICE_CLOSE,
    PRACTICE_EQUAL,
};
static const unsigned char infix_real_branches[] = {
    PRACTICE_AC, PRACTICE_OPEN, PRACTICE_SQRT, PRACTICE_9, PRACTICE_SQUARE, PRACTICE_ADD, PRACTICE_4, PRACTICE_0,
    PRACTICE_SQUARE, PRACTICE_CLOSE, PRACTICE_ADD, PRACTICE_LN, PRACTICE_E, PRACTICE_INFIX_POWER, PRACTICE_3,
    PRACTICE_CLOSE, PRACTICE_ADD, PRACTICE_OPEN, PRACTICE_3, PRACTICE_ADD, PRACTICE_2, PRACTICE_MUL, PRACTICE_I,
    PRACTICE_CLOSE, PRACTICE_CLOSE, PRACTICE_DIV, PRACTICE_OPEN, PRACTICE_SQRT, PRACTICE_5, PRACTICE_SQUARE,
    PRACTICE_ADD, PRACTICE_1, PRACTICE_2, PRACTICE_SQUARE, PRACTICE_CLOSE, PRACTICE_SUB, PRACTICE_LOG, PRACTICE_1,
    PRACTICE_0, PRACTICE_0, PRACTICE_CLOSE, PRACTICE_CLOSE, PRACTICE_EQUAL,
};
static const unsigned char infix_complex_powers[] = {
    PRACTICE_AC, PRACTICE_OPEN, PRACTICE_OPEN, PRACTICE_2, PRACTICE_ADD, PRACTICE_3, PRACTICE_MUL, PRACTICE_I,
    PRACTICE_CLOSE, PRACTICE_INFIX_POWER, PRACTICE_3, PRACTICE_ADD, PRACTICE_OPEN, PRACTICE_1, PRACTICE_SUB,
    PRACTICE_2, PRACTICE_MUL, PRACTICE_I, PRACTICE_CLOSE, PRACTICE_SQUARE, PRACTICE_CLOSE, PRACTICE_DIV,
    PRACTICE_OPEN, PRACTICE_OPEN, PRACTICE_2, PRACTICE_SUB, PRACTICE_I, PRACTICE_CLOSE, PRACTICE_MUL, PRACTICE_OPEN,
    PRACTICE_1, PRACTICE_ADD, PRACTICE_I, PRACTICE_CLOSE, PRACTICE_CLOSE, PRACTICE_EQUAL,
};
static const unsigned char infix_mixed_degrees[] = {
    PRACTICE_AC, PRACTICE_OPEN, PRACTICE_OPEN, PRACTICE_2, PRACTICE_ADD, PRACTICE_3, PRACTICE_MUL, PRACTICE_I,
    PRACTICE_CLOSE, PRACTICE_INFIX_POWER, PRACTICE_3, PRACTICE_ADD, PRACTICE_SQRT, PRACTICE_5, PRACTICE_SQUARE,
    PRACTICE_ADD, PRACTICE_1, PRACTICE_2, PRACTICE_SQUARE, PRACTICE_CLOSE, PRACTICE_MUL, PRACTICE_SIN, PRACTICE_3,
    PRACTICE_0, PRACTICE_CLOSE, PRACTICE_CLOSE, PRACTICE_DIV, PRACTICE_OPEN, PRACTICE_OPEN, PRACTICE_1, PRACTICE_SUB,
    PRACTICE_I, PRACTICE_CLOSE, PRACTICE_MUL, PRACTICE_OPEN, PRACTICE_2, PRACTICE_ADD, PRACTICE_I, PRACTICE_CLOSE,
    PRACTICE_CLOSE, PRACTICE_ADD, PRACTICE_LN, PRACTICE_E, PRACTICE_INFIX_POWER, PRACTICE_3, PRACTICE_CLOSE,
    PRACTICE_EQUAL,
};
static const unsigned char infix_final_degrees[] = {
    PRACTICE_AC, PRACTICE_OPEN, PRACTICE_OPEN, PRACTICE_OPEN, PRACTICE_2, PRACTICE_ADD, PRACTICE_3, PRACTICE_MUL,
    PRACTICE_I, PRACTICE_CLOSE, PRACTICE_INFIX_POWER, PRACTICE_3, PRACTICE_ADD, PRACTICE_OPEN, PRACTICE_1,
    PRACTICE_SUB, PRACTICE_2, PRACTICE_MUL, PRACTICE_I, PRACTICE_CLOSE, PRACTICE_SQUARE, PRACTICE_CLOSE, PRACTICE_DIV,
    PRACTICE_OPEN, PRACTICE_OPEN, PRACTICE_2, PRACTICE_SUB, PRACTICE_I, PRACTICE_CLOSE, PRACTICE_MUL, PRACTICE_OPEN,
    PRACTICE_1, PRACTICE_ADD, PRACTICE_I, PRACTICE_CLOSE, PRACTICE_CLOSE, PRACTICE_ADD, PRACTICE_LN, PRACTICE_E,
    PRACTICE_INFIX_POWER, PRACTICE_SQRT, PRACTICE_9, PRACTICE_SQUARE, PRACTICE_ADD, PRACTICE_4, PRACTICE_0,
    PRACTICE_SQUARE, PRACTICE_CLOSE, PRACTICE_CLOSE, PRACTICE_CLOSE, PRACTICE_DIV, PRACTICE_OPEN, PRACTICE_SQRT,
    PRACTICE_5, PRACTICE_SQUARE, PRACTICE_ADD, PRACTICE_1, PRACTICE_2, PRACTICE_SQUARE, PRACTICE_CLOSE, PRACTICE_DIV,
    PRACTICE_SIN, PRACTICE_3, PRACTICE_0, PRACTICE_CLOSE, PRACTICE_ADD, PRACTICE_LOG, PRACTICE_1, PRACTICE_0,
    PRACTICE_0, PRACTICE_0, PRACTICE_CLOSE, PRACTICE_CLOSE, PRACTICE_EQUAL,
};
static const unsigned char infix_radians[] = {
    PRACTICE_AC, PRACTICE_SIN, PRACTICE_PI, PRACTICE_DIV, PRACTICE_6, PRACTICE_CLOSE, PRACTICE_ADD, PRACTICE_COS,
    PRACTICE_PI, PRACTICE_DIV, PRACTICE_3, PRACTICE_CLOSE, PRACTICE_EQUAL,
};
static const unsigned char infix_mixed_radians[] = {
    PRACTICE_AC, PRACTICE_OPEN, PRACTICE_OPEN, PRACTICE_2, PRACTICE_ADD, PRACTICE_3, PRACTICE_MUL, PRACTICE_I,
    PRACTICE_CLOSE, PRACTICE_INFIX_POWER, PRACTICE_3, PRACTICE_ADD, PRACTICE_SQRT, PRACTICE_5, PRACTICE_SQUARE,
    PRACTICE_ADD, PRACTICE_1, PRACTICE_2, PRACTICE_SQUARE, PRACTICE_CLOSE, PRACTICE_MUL, PRACTICE_SIN, PRACTICE_PI,
    PRACTICE_DIV, PRACTICE_6, PRACTICE_CLOSE, PRACTICE_CLOSE, PRACTICE_DIV, PRACTICE_OPEN, PRACTICE_OPEN, PRACTICE_1,
    PRACTICE_SUB, PRACTICE_I, PRACTICE_CLOSE, PRACTICE_MUL, PRACTICE_OPEN, PRACTICE_2, PRACTICE_ADD, PRACTICE_I,
    PRACTICE_CLOSE, PRACTICE_CLOSE, PRACTICE_ADD, PRACTICE_LN, PRACTICE_E, PRACTICE_INFIX_POWER, PRACTICE_3,
    PRACTICE_CLOSE, PRACTICE_EQUAL,
};
static const unsigned char infix_final_radians[] = {
    PRACTICE_AC, PRACTICE_OPEN, PRACTICE_OPEN, PRACTICE_OPEN, PRACTICE_2, PRACTICE_ADD, PRACTICE_3, PRACTICE_MUL,
    PRACTICE_I, PRACTICE_CLOSE, PRACTICE_INFIX_POWER, PRACTICE_3, PRACTICE_ADD, PRACTICE_OPEN, PRACTICE_1,
    PRACTICE_SUB, PRACTICE_2, PRACTICE_MUL, PRACTICE_I, PRACTICE_CLOSE, PRACTICE_SQUARE, PRACTICE_CLOSE, PRACTICE_DIV,
    PRACTICE_OPEN, PRACTICE_OPEN, PRACTICE_2, PRACTICE_SUB, PRACTICE_I, PRACTICE_CLOSE, PRACTICE_MUL, PRACTICE_OPEN,
    PRACTICE_1, PRACTICE_ADD, PRACTICE_I, PRACTICE_CLOSE, PRACTICE_CLOSE, PRACTICE_ADD, PRACTICE_LN, PRACTICE_E,
    PRACTICE_INFIX_POWER, PRACTICE_SQRT, PRACTICE_9, PRACTICE_SQUARE, PRACTICE_ADD, PRACTICE_4, PRACTICE_0,
    PRACTICE_SQUARE, PRACTICE_CLOSE, PRACTICE_CLOSE, PRACTICE_CLOSE, PRACTICE_DIV, PRACTICE_OPEN, PRACTICE_SQRT,
    PRACTICE_5, PRACTICE_SQUARE, PRACTICE_ADD, PRACTICE_1, PRACTICE_2, PRACTICE_SQUARE, PRACTICE_CLOSE, PRACTICE_DIV,
    PRACTICE_SIN, PRACTICE_PI, PRACTICE_DIV, PRACTICE_6, PRACTICE_CLOSE, PRACTICE_ADD, PRACTICE_LOG, PRACTICE_1,
    PRACTICE_0, PRACTICE_0, PRACTICE_0, PRACTICE_CLOSE, PRACTICE_CLOSE, PRACTICE_EQUAL,
};

typedef struct {
    const unsigned char *keys;
    size_t count;
} calc_practice_sequence_t;

static const calc_practice_sequence_t infix_sequences[] = {
    [ 0] = {infix_order, sizeof infix_order},
    [ 1] = {infix_brackets, sizeof infix_brackets},
    [ 2] = {infix_triangle, sizeof infix_triangle},
    [ 3] = {infix_degrees, sizeof infix_degrees},
    [ 4] = {infix_logs, sizeof infix_logs},
    [ 5] = {infix_reuse, sizeof infix_reuse},
    [ 6] = {infix_conjugates, sizeof infix_conjugates},
    [ 7] = {infix_quotient, sizeof infix_quotient},
    [ 8] = {infix_real_branches, sizeof infix_real_branches},
    [ 9] = {infix_complex_powers, sizeof infix_complex_powers},
    [10] = {infix_mixed_degrees, sizeof infix_mixed_degrees},
    [11] = {infix_final_degrees, sizeof infix_final_degrees},
};

static const calc_practice_sequence_t infix_radian_variants[sizeof infix_sequences / sizeof *infix_sequences] = {
    [ 3] = {infix_radians, sizeof infix_radians},
    [10] = {infix_mixed_radians, sizeof infix_mixed_radians},
    [11] = {infix_final_radians, sizeof infix_final_radians},
};

static const calc_practice_t practices[] = {
    {
        "1. Operand order", "18 ÷ (7 − 4)", "18/(7-4)", "6",
        "Keep 18 below the subtraction. Division computes Y ÷ X, so the final operands are Y=18 and X=3.",
        practice_order, sizeof practice_order,
        "Evaluate 7−4=3 first, then divide 18 by 3 to obtain 6."
    },
    {
        "2. Grouped arithmetic", "(7 + 5) × (9 − 4)", "(7+5)*(9-4)", "60",
        "Form 12 first, keep it on the stack, then form 5 above it and multiply.",
        practice_brackets, sizeof practice_brackets,
        "The parenthesised sums give 12 and 5. Their product is 60."
    },
    {
        "3. A right triangle", "√(9² + 40²)", "sqrt(9^2+40^2)", "41",
        "Square each length, add 81 and 1600, then take the square root of 1681. Apply x² directly to each pending number.",
        practice_triangle, sizeof practice_triangle,
        "9²+40² = 81+1600 = 1681. Its positive square root is 41."
    },
    {
        "4. Angles in DEG", "sin(30°) + cos(60°)", "sin(30)+cos(60)", "1",
        "Keep DEG selected and leave Inv and Hyp off. Each trigonometric value is one-half; add them.",
        practice_degrees, sizeof practice_degrees,
        "With DEG selected, sin(30°)=1/2 and cos(60°)=1/2. Their sum is 1."
    },
    {
        "5. Two logarithms", "(ln(e³) + log₁₀(1000)) ÷ 2", "(ln(e^3)+log(1000))/2", "3",
        "Raise e to 3, then use ln to recover 3. The log key gives log₁₀(1000)=3. Add and divide by 2.",
        practice_logs, sizeof practice_logs,
        "ln(e³)=3 and log₁₀(1000)=3. Add them, then divide by 2 to obtain 3."
    },
    {
        "6. Reuse a polynomial's argument", "x³ − 2x² + x, where x = 2 + 3", "(2+3)^3-2*(2+3)^2+(2+3)", "80",
        "Form x=5 once. Dup and Swap retain copies while building x³=125 and 2x²−x=45.\n"
        "After Dup, Dup, x², Swap, ×, the stack is Y=5, X=125.\n"
        "Swap, Dup, x², 2, ×, Swap, − leaves Y=125, X=45. Subtract once more to obtain 80.",
        practice_reuse, sizeof practice_reuse,
        "The repeated parenthesised argument is 5. Evaluate 5³−2×5²+5 = 125−50+5 = 80."
    },
    {
        "7. Complex conjugates", "(3 + 2i)(3 − 2i)", "(3+2*i)*(3-2*i)", "13",
        "Build the two factors separately, then multiply. The imaginary parts cancel: 9 + 4 = 13.",
        practice_conjugates, sizeof practice_conjugates,
        "Expand the product: 9−6i+6i−4i² = 9+4 = 13."
    },
    {
        "8. A complex quotient", "(1 + 2i) ÷ (1 − 2i)", "(1+2*i)/(1-2*i)", "-0.6 + 0.8i",
        "Build the numerator first and the denominator above it, then divide. Multiplying by the conjugate gives "
        "(−3 + 4i)/5 = −0.6 + 0.8i.",
        practice_quotient, sizeof practice_quotient,
        "Multiply numerator and denominator by 1+2i: (1+2i)²/5 = (−3+4i)/5 = −0.6+0.8i."
    },
    {
        "9. Two mixed branches", "(√(9² + 40²) + ln(e³) + 3 + 2i) ÷ (√(5² + 12²) − log₁₀(100))",
        "(sqrt(9^2+40^2)+ln(e^3)+(3+2*i))/(sqrt(5^2+12^2)-log(100))", "47/11 + (2/11)*i",
        "Build the complete numerator and leave it on the stack while forming the denominator above it.\n"
        "The two roots are 41 and 13. The logarithms are 3 and 2.\n"
        "The numerator is 47+2i and the denominator is 11, giving 47/11 + (2/11)i.",
        practice_real_branches, sizeof practice_real_branches,
        "The two roots are 41 and 13; the logarithms are 3 and 2. The grouped numerator is 47+2i and the "
        "denominator is 11, giving 47/11 + (2/11)i."
    },
    {
        "10. Powers of complex numbers", "((2 + 3i)³ + (1 − 2i)²) ÷ ((2 − i)(1 + i))",
        "((2+3*i)^3+(1-2*i)^2)/((2-i)*(1+i))", "-14.2 + 6.4i",
        "Keep the cubed term while squaring the second complex value, then add.\n"
        "(2+3i)³ = −46+9i and (1−2i)² = −3−4i, so the numerator is −49+5i.\n"
        "The denominator is (2−i)(1+i)=3+i. Divide to obtain −14.2+6.4i.",
        practice_complex_powers, sizeof practice_complex_powers,
        "(2+3i)³ = −46+9i and (1−2i)² = −3−4i. Their sum is −49+5i. The denominator is 3+i, so the quotient is "
        "−14.2+6.4i."
    },
    {
        "11. Combine complex and real functions",
        "((2 + 3i)³ + √(5² + 12²) × sin(30°)) ÷ ((1 − i)(2 + i)) + ln(e³)",
        "((2+3*i)^3+sqrt(5^2+12^2)*sin(30))/((1-i)*(2+i))+ln(e^3)", "-9.75 - 1.25i",
        "In DEG, use 30 for the sine argument. Build the cubed complex term, then the root and sine above it.\n"
        "The numerator is (−46+9i)+13/2 = −39.5+9i. The denominator is 3−i.\n"
        "Their quotient is −12.75−1.25i. Add ln(e³)=3 to obtain −9.75−1.25i.",
        practice_mixed_degrees, sizeof practice_mixed_degrees,
        "With DEG selected, sin(30°)=1/2. The numerator is −39.5+9i and the denominator is 3−i. Their quotient is "
        "−12.75−1.25i; adding ln(e³)=3 gives −9.75−1.25i."
    },
    {
        "12. Final challenge: a nested complex fraction",
        "[ ((2 + 3i)³ + (1 − 2i)²)/((2 − i)(1 + i)) + ln(e^√(9² + 40²)) ] ÷ "
        "[ √(5² + 12²)/sin(30°) + log₁₀(1000) ]",
        "(((2+3*i)^3+(1-2*i)^2)/((2-i)*(1+i))+ln(e^sqrt(9^2+40^2)))/(sqrt(5^2+12^2)/sin(30)+log(1000))",
        "134/145 + (32/145)*i",
        "In DEG, use 30 for the sine argument. Plan the outer numerator and denominator separately.\n"
        "First form the complex quotient from exercise 10: −14.2+6.4i. Leave it on the stack.\n"
        "Push e, form √(9²+40²)=41 above it, raise e to that power and apply ln. Add 41 to the saved quotient.\n"
        "The outer numerator is 26.8+6.4i. Keep it while forming √(5²+12²)/sin(30°)+log₁₀(1000)=13/(1/2)+3=29.\n"
        "Divide Y by X: (26.8+6.4i)/29 = 134/145 + (32/145)i.",
        practice_final_degrees, sizeof practice_final_degrees,
        "Parentheses group the two complete outer sums before division. The complex quotient is −14.2+6.4i and "
        "ln(e^√(9²+40²))=41, giving numerator 26.8+6.4i. In DEG, the denominator is 13/(1/2)+3=29. Divide to "
        "obtain 134/145 + (32/145)i."
    },
};

_Static_assert(sizeof practices / sizeof *practices == sizeof infix_sequences / sizeof *infix_sequences,
               "Each practice exercise requires an authored Infix keypad sequence");

static const calc_practice_t radians_angle = {
    "4. Angles in RAD", "sin(π/6) + cos(π/3)", "sin(pi/6)+cos(pi/3)", "1",
    "Keep RAD selected and leave Inv and Hyp off. Form each angle using π and division. Each trigonometric "
    "value is one-half; add them.",
    practice_radians, sizeof practice_radians,
    "With RAD selected, sin(π/6)=1/2 and cos(π/3)=1/2. Their sum is 1."
};

static const calc_practice_t radians_mixed = {
    "11. Combine complex and real functions",
    "((2 + 3i)³ + √(5² + 12²) × sin(π/6)) ÷ ((1 − i)(2 + i)) + ln(e³)",
    "((2+3*i)^3+sqrt(5^2+12^2)*sin(pi/6))/((1-i)*(2+i))+ln(e^3)", "-9.75 - 1.25i",
    "In RAD, form π/6 for the sine argument. Build the cubed complex term, then the root and sine above it.\n"
    "The numerator is (−46+9i)+13/2 = −39.5+9i. The denominator is 3−i.\n"
    "Their quotient is −12.75−1.25i. Add ln(e³)=3 to obtain −9.75−1.25i.",
    practice_mixed_radians, sizeof practice_mixed_radians,
    "With RAD selected, sin(π/6)=1/2. The numerator is −39.5+9i and the denominator is 3−i. Their quotient is "
    "−12.75−1.25i; adding ln(e³)=3 gives −9.75−1.25i."
};

static const calc_practice_t radians_final = {
    "12. Final challenge: a nested complex fraction",
    "[ ((2 + 3i)³ + (1 − 2i)²)/((2 − i)(1 + i)) + ln(e^√(9² + 40²)) ] ÷ "
    "[ √(5² + 12²)/sin(π/6) + log₁₀(1000) ]",
    "(((2+3*i)^3+(1-2*i)^2)/((2-i)*(1+i))+ln(e^sqrt(9^2+40^2)))/(sqrt(5^2+12^2)/sin(pi/6)+log(1000))",
    "134/145 + (32/145)*i",
    "In RAD, form π/6 for the sine argument. Plan the outer numerator and denominator separately.\n"
    "First form the complex quotient from exercise 10: −14.2+6.4i. Leave it on the stack.\n"
    "Push e, form √(9²+40²)=41 above it, raise e to that power and apply ln. Add 41 to the saved quotient.\n"
    "The outer numerator is 26.8+6.4i. Keep it while forming √(5²+12²)/sin(π/6)+log₁₀(1000)=13/(1/2)+3=29.\n"
    "Divide Y by X: (26.8+6.4i)/29 = 134/145 + (32/145)i.",
    practice_final_radians, sizeof practice_final_radians,
    "Parentheses group the two complete outer sums before division. The complex quotient is −14.2+6.4i and "
    "ln(e^√(9²+40²))=41, giving numerator 26.8+6.4i. In RAD, the denominator is 13/(1/2)+3=29. Divide to "
    "obtain 134/145 + (32/145)i."
};

/* This bounded direct index mirrors the exercise positions; only angle-dependent subjects need alternatives. */
static const calc_practice_t *const radians_variants[sizeof practices / sizeof *practices] = {
    [ 3] = &radians_angle,
    [10] = &radians_mixed,
    [11] = &radians_final,
};

/* Return the fixed number of exercise subjects, excluding alternative RAD wording. */
size_t calc_practice_count(void)
{
    return sizeof practices / sizeof *practices;
}

/* Select the current angle convention without evaluating a question or modifying settings. */
const calc_practice_t *calc_practice_at(size_t index, bool degrees)
{
    if (index >= calc_practice_count()) return NULL;
    return !degrees && radians_variants[index] ? radians_variants[index] : &practices[index];
}

/* Borrow a practice key using the sequence's compact direct index. */
const calc_practice_key_t *calc_practice_key_at(const calc_practice_t *practice, size_t index)
{
    return practice && index < practice->count ? &practice_keys[practice->keys[index]] : NULL;
}

static const calc_practice_sequence_t *calc_practice_infix_sequence(size_t index, bool degrees)
{
    if (index >= sizeof infix_sequences / sizeof *infix_sequences)
        return NULL;
    return !degrees && infix_radian_variants[index].count ? &infix_radian_variants[index] : &infix_sequences[index];
}

/* Count the authored keypad solution without parsing the exercise's mathematical source. */
size_t calc_practice_infix_key_count(size_t index, bool degrees)
{
    const calc_practice_sequence_t *sequence = calc_practice_infix_sequence(index, degrees);
    return sequence ? sequence->count : 0;
}

/* Borrow the exact caption and insertion fragment of one Infix calculator button. */
const calc_practice_key_t *calc_practice_infix_key_at(size_t index, bool degrees, size_t position)
{
    const calc_practice_sequence_t *sequence = calc_practice_infix_sequence(index, degrees);
    return sequence && position < sequence->count ? &practice_keys[sequence->keys[position]] : NULL;
}
