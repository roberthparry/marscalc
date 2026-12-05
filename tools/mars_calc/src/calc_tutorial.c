/**
 * @file calc_tutorial.c
 * @brief Exact teaching traces for RPN entry, stack movement and a multi-stage complex calculation.
 *
 * The offline Help renderer and native guide checks consume the same immutable key-by-key snapshots.
 * Pending digits are separate from committed operands; values are ordered from the stack's bottom to X.
 * The longer calculation shares its opening and final steps between DEG and RAD, varying only the angle
 * input and algebra. Separate graded exercises live in calc_practice.c and use the same shared interface.
 * Reading the data performs no numerical work and never changes the user's calculator.
 */
#include <stddef.h>

#define MARS_SHARED_CALC_INTERNAL_ACCESS
#include "calc_tutorial_internal.h"

static const calc_tutorial_step_t precedence[] = {
    {
        "AC", "clear-control", CALC_TUTORIAL_CLEAR, "clear", "",
        0, {NULL},
        "Start with an empty stack. AC also clears stored memory."
    },
    {
        "2", "numeric", CALC_TUTORIAL_DIGIT, "2", "2",
        0, {NULL},
        "Typing starts a pending entry; X has not changed yet."
    },
    {
        "Enter↑", "operator", CALC_TUTORIAL_ENTER, "enter", "",
        1, {"2"},
        "Commit 2 to the stack as X."
    },
    {
        "3", "numeric", CALC_TUTORIAL_DIGIT, "3", "3",
        1, {"2"},
        "Keep 2 on the stack while typing the next operand."
    },
    {
        "Enter↑", "operator", CALC_TUTORIAL_ENTER, "enter", "",
        2, {"2", "3"},
        "Commit 3 as X; the preceding 2 moves to Y."
    },
    {
        "4", "numeric", CALC_TUTORIAL_DIGIT, "4", "4",
        2, {"2", "3"},
        "Type the second operand of the multiplication."
    },
    {
        "×", "operator", CALC_TUTORIAL_OPERATION, "*", "",
        2, {"2", "12"},
        "Commit the pending 4 and multiply 3 × 4; 2 remains below the result."
    },
    {
        "+", "operator", CALC_TUTORIAL_OPERATION, "+", "",
        1, {"14"},
        "Add Y=2 to X=12. The whole expression is now 14."
    },
};

static const calc_tutorial_step_t complex_start[] = {
    {
        "AC", "clear-control", CALC_TUTORIAL_CLEAR, "clear", "",
        0, {NULL},
        "Start a fresh calculation; AC also clears memory."
    },
    {
        "2", "numeric", CALC_TUTORIAL_DIGIT, "2", "2",
        0, {NULL},
        "Type the real component of 2+3i."
    },
    {
        "Enter↑", "operator", CALC_TUTORIAL_ENTER, "enter", "",
        1, {"2"},
        "Commit 2 to X."
    },
    {
        "3", "numeric", CALC_TUTORIAL_DIGIT, "3", "3",
        1, {"2"},
        "Type the imaginary coefficient."
    },
    {
        "Enter↑", "operator", CALC_TUTORIAL_ENTER, "enter", "",
        2, {"2", "3"},
        "Commit 3 above the saved 2."
    },
    {
        "i", "digit", CALC_TUTORIAL_CONSTANT, "i", "",
        3, {"2", "3", "i"},
        "Push the imaginary unit as a separate operand."
    },
    {
        "×", "operator", CALC_TUTORIAL_OPERATION, "*", "",
        2, {"2", "3i"},
        "Multiply 3 by i."
    },
    {
        "+", "operator", CALC_TUTORIAL_OPERATION, "+", "",
        1, {"2+3i"},
        "Form the first complex factor."
    },
    {
        "x²", "function", CALC_TUTORIAL_OPERATION, "square", "",
        1, {"-5+12i"},
        "Square 2+3i: 4+12i−9=−5+12i."
    },
    {
        "5", "numeric", CALC_TUTORIAL_DIGIT, "5", "5",
        1, {"-5+12i"},
        "Keep the complex result while starting the hypotenuse."
    },
    {
        "x²", "function", CALC_TUTORIAL_OPERATION, "square", "",
        2, {"-5+12i", "25"},
        "The x² key commits the pending 5 and squares it; Enter↑ is unnecessary."
    },
    {
        "1", "numeric", CALC_TUTORIAL_DIGIT, "1", "1",
        2, {"-5+12i", "25"},
        "Start typing 12; the pending entry is currently 1."
    },
    {
        "2", "numeric", CALC_TUTORIAL_DIGIT, "2", "12",
        2, {"-5+12i", "25"},
        "Complete 12; typing has not pushed another stack value."
    },
    {
        "x²", "function", CALC_TUTORIAL_OPERATION, "square", "",
        3, {"-5+12i", "25", "144"},
        "Square the pending 12 directly; 25 and the complex result stay below it."
    },
    {
        "+", "operator", CALC_TUTORIAL_OPERATION, "+", "",
        2, {"-5+12i", "169"},
        "Add 25 and 144."
    },
    {
        "√x", "function", CALC_TUTORIAL_OPERATION, "sqrt", "",
        2, {"-5+12i", "13"},
        "Take the square root to obtain the hypotenuse 13."
    },
};

static const calc_tutorial_step_t degree_angle[] = {
    {
        "3", "numeric", CALC_TUTORIAL_DIGIT, "3", "3",
        2, {"-5+12i", "13"},
        "Start typing the angle 30."
    },
    {
        "0", "numeric", CALC_TUTORIAL_DIGIT, "0", "30",
        2, {"-5+12i", "13"},
        "Complete the angle; DEG was selected before starting."
    },
    {
        "sin", "function", CALC_TUTORIAL_OPERATION, "sin", "",
        3, {"-5+12i", "13", "0.5"},
        "Apply sin directly to the pending 30. With Inv and Hyp off, sin(30°)=1/2."
    },
};

static const calc_tutorial_step_t radian_angle[] = {
    {
        "π", "pi-symbol", CALC_TUTORIAL_CONSTANT, "pi", "",
        3, {"-5+12i", "13", "pi"},
        "Push π while preserving the numerator term and hypotenuse."
    },
    {
        "6", "numeric", CALC_TUTORIAL_DIGIT, "6", "6",
        3, {"-5+12i", "13", "pi"},
        "Type the divisor used to form π/6 radians."
    },
    {
        "÷", "operator", CALC_TUTORIAL_OPERATION, "/", "",
        3, {"-5+12i", "13", "pi/6"},
        "The ÷ key commits the pending 6 and divides π by it to obtain the radian argument."
    },
    {
        "sin", "function", CALC_TUTORIAL_OPERATION, "sin", "",
        3, {"-5+12i", "13", "0.5"},
        "With Inv and Hyp off, sin(π/6)=1/2 in RAD mode."
    },
};

static const calc_tutorial_step_t complex_finish[] = {
    {
        "×", "operator", CALC_TUTORIAL_OPERATION, "*", "",
        2, {"-5+12i", "6.5"},
        "Multiply the hypotenuse by the sine."
    },
    {
        "+", "operator", CALC_TUTORIAL_OPERATION, "+", "",
        1, {"1.5+12i"},
        "Finish the numerator: −5+12i+6.5=1.5+12i."
    },
    {
        "1", "numeric", CALC_TUTORIAL_DIGIT, "1", "1",
        1, {"1.5+12i"},
        "Leave the numerator on the stack while building the denominator."
    },
    {
        "Enter↑", "operator", CALC_TUTORIAL_ENTER, "enter", "",
        2, {"1.5+12i", "1"},
        "Commit 1 above the saved numerator."
    },
    {
        "i", "digit", CALC_TUTORIAL_CONSTANT, "i", "",
        3, {"1.5+12i", "1", "i"},
        "Push i for the first denominator factor."
    },
    {
        "−", "operator", CALC_TUTORIAL_OPERATION, "-", "",
        2, {"1.5+12i", "1-i"},
        "Subtract X=i from Y=1; the result is 1−i."
    },
    {
        "2", "numeric", CALC_TUTORIAL_DIGIT, "2", "2",
        2, {"1.5+12i", "1-i"},
        "Start the second denominator factor."
    },
    {
        "Enter↑", "operator", CALC_TUTORIAL_ENTER, "enter", "",
        3, {"1.5+12i", "1-i", "2"},
        "Commit 2 while preserving the first factor."
    },
    {
        "i", "digit", CALC_TUTORIAL_CONSTANT, "i", "",
        4, {"1.5+12i", "1-i", "2", "i"},
        "Push i. This is the deepest stack in the calculation: T, Z, Y and X."
    },
    {
        "+", "operator", CALC_TUTORIAL_OPERATION, "+", "",
        3, {"1.5+12i", "1-i", "2+i"},
        "Form the second factor, 2+i."
    },
    {
        "×", "operator", CALC_TUTORIAL_OPERATION, "*", "",
        2, {"1.5+12i", "3-i"},
        "Multiply (1−i)(2+i)=3−i; the numerator is still Y."
    },
    {
        "÷", "operator", CALC_TUTORIAL_OPERATION, "/", "",
        1, {"-0.75+3.75i"},
        "Divide the saved numerator Y by the denominator X."
    },
    {
        "e", "digit", CALC_TUTORIAL_CONSTANT, "e", "",
        2, {"-0.75+3.75i", "e"},
        "Push Euler's constant as a separate operand."
    },
    {
        "x²", "function", CALC_TUTORIAL_OPERATION, "square", "",
        2, {"-0.75+3.75i", "e^2"},
        "Square e; its value is approximately 7.38905609893."
    },
    {
        "ln", "function", CALC_TUTORIAL_OPERATION, "ln", "",
        2, {"-0.75+3.75i", "2"},
        "Take ln(e²)=2 without disturbing the complex quotient."
    },
    {
        "+", "operator", CALC_TUTORIAL_OPERATION, "+", "",
        1, {"1.25+3.75i"},
        "Add the final 2. The result is 5/4+(15/4)i."
    },
};

static const calc_tutorial_t tutorials[] = {
    {
        "Keep intermediate results on the stack",
        "2 + 3 × 4",
        NULL, NULL, NULL,
        "2+3*4", "14",
        "Select RPN. Multiplication takes the two operands nearest X; the earlier 2 waits in Y until the final addition.",
        "Typing changes only the pending entry. Enter↑ commits it to X. The × key can commit the pending 4 and apply "
        "the operation in one press. After each binary operation, the two operands are replaced by one result.",
        precedence, NULL, NULL, 8, 0, 0, 8
    },
    {
        "A longer calculation with complex numbers",
        "((2 + 3i)² + √(5² + 12²) × sin(30°)) / ((1 − i)(2 + i)) + ln(e²)",
        "(2 + 3i)² + √(5² + 12²) × sin(30°)", "(1 − i)(2 + i)", "+ ln(e²)",
        "((2+3*i)^2+sqrt(5^2+12^2)*sin(30))/((1-i)*(2+i))+ln(e^2)", "1.25 + 3.75i",
        "Your angle mode is DEG, so type 30 for the sine argument. Leave Inv and Hyp off. In Infix, type the expression "
        "below and press =. In RPN, follow each illustrated key; no = key or parentheses are needed.",
        "Build the numerator first and keep it on the stack. Form the denominator above it, multiply its factors "
        "and divide Y by X. Evaluate ln(e²) above the quotient, then add.\n\n"
        "(2+3i)² = −5+12i\n"
        "√(5²+12²) × sin(30°) = 13 × 1/2 = 6.5\n"
        "Numerator = 1.5+12i; denominator = 3−i\n"
        "(1.5+12i)/(3−i) = −0.75+3.75i\n"
        "ln(e²) = 2\n"
        "Answer = 1.25+3.75i = 5/4 + (15/4)i",
        complex_start, degree_angle, complex_finish, 16, 3, 16, 35
    },
    {
        "A longer calculation with complex numbers",
        "((2 + 3i)² + √(5² + 12²) × sin(π/6)) / ((1 − i)(2 + i)) + ln(e²)",
        "(2 + 3i)² + √(5² + 12²) × sin(π/6)", "(1 − i)(2 + i)", "+ ln(e²)",
        "((2+3*i)^2+sqrt(5^2+12^2)*sin(pi/6))/((1-i)*(2+i))+ln(e^2)", "1.25 + 3.75i",
        "Your angle mode is RAD, so form π/6 for the sine argument: push π, type 6, then press ÷. Leave Inv "
        "and Hyp off. In Infix, type the expression below and press =. In RPN, follow each illustrated key.",
        "Build the numerator first and keep it on the stack. Form the denominator above it, multiply its factors "
        "and divide Y by X. Evaluate ln(e²) above the quotient, then add.\n\n"
        "(2+3i)² = −5+12i\n"
        "√(5²+12²) × sin(π/6) = 13 × 1/2 = 6.5\n"
        "Numerator = 1.5+12i; denominator = 3−i\n"
        "(1.5+12i)/(3−i) = −0.75+3.75i\n"
        "ln(e²) = 2\n"
        "Answer = 1.25+3.75i = 5/4 + (15/4)i",
        complex_start, radian_angle, complex_finish, 16, 4, 16, 36
    }
};

/* Borrow the number of lesson subjects; angle variants share the second subject. */
size_t calc_tutorial_count(void)
{
    return 2;
}

/* Select an immutable angle-appropriate lesson without changing the calculator's mode. */
const calc_tutorial_t *calc_tutorial_at(size_t index, bool degrees)
{
    if (index == 0) return &tutorials[0];
    return index == 1 ? &tutorials[degrees ? 1 : 2] : NULL;
}

/* Index the shared opening, angle-specific input and shared finish with fixed-cost bounds checks. */
const calc_tutorial_step_t *calc_tutorial_step_at(const calc_tutorial_t *tutorial, size_t index)
{
    if (!tutorial || index >= tutorial->count) return NULL;
    if (index < tutorial->initial_count) return &tutorial->steps[index];
    index -= tutorial->initial_count;
    if (index < tutorial->angle_count) return &tutorial->angle_steps[index];
    return &tutorial->final_steps[index - tutorial->angle_count];
}
