/**
 * @file calc_help_topics.c
 * @brief Illustrated offline instructions using the calculator's native key styles and existing cog icon.
 *
 * Topic sections pair compact control illustrations with readable prose. Generated keypad descriptors supply
 * mathematical captions; the existing calculator CSS and icon theme supply their appearance in every skin.
 * Key illustrations are non-interactive. The precision topic also offers an isolated practice slider built by
 * the same constructor as Settings, without changing calculator state or preferences.
 * Search text is assembled from the same sections and captions once during guide construction.
 */
#include <string.h>

#include "mars_precision.h"
#define MARS_SHARED_CALC_INTERNAL_ACCESS
#include "calc_fraction_internal.h"
#define MARS_SHARED_CALC_INTERNAL_ACCESS
#include "calc_keypad_internal.h"
#define MARS_SHARED_CALC_INTERNAL_ACCESS
#include "calc_header_internal.h"
#define MARS_CALC_INTERNAL_ACCESS
#include "calc_help_topics_internal.h"
#define MARS_CALC_INTERNAL_ACCESS
#include "calc_help_sequence_internal.h"
#define MARS_CALC_INTERNAL_ACCESS
#include "calc_help_usage_internal.h"
#define MARS_CALC_INTERNAL_ACCESS
#include "calc_settings_internal.h"

typedef enum {
    HELP_RPN,
    HELP_INFIX,
    HELP_RAD,
    HELP_DEG,
    HELP_COG,
    HELP_ONE,
    HELP_TWO,
    HELP_THREE,
    HELP_FOUR,
    HELP_PLUS,
    HELP_TIMES,
    HELP_EQUAL,
    HELP_ENTER,
    HELP_I,
    HELP_PI,
    HELP_E,
    HELP_EE,
    HELP_SIGN,
    HELP_DIVIDE,
    HELP_POWER,
    HELP_DUP,
    HELP_SWAP,
    HELP_DROP,
    HELP_DOWN,
    HELP_UP,
    HELP_STACK,
    HELP_INV,
    HELP_HYP,
    HELP_FUNCTIONS,
    HELP_FACTORIAL,
    HELP_PERCENT,
    HELP_DEC,
    HELP_FRAC,
    HELP_A_OVER_B,
    HELP_MIXED,
    HELP_DMS,
    HELP_LESS,
    HELP_MORE,
    HELP_MS,
    HELP_MR,
    HELP_AC,
    HELP_COPY,
    HELP_CANCEL,
    HELP_ZERO,
    HELP_POINT,
    HELP_FIVE,
    HELP_SIX,
    HELP_SQRT,
    HELP_CONTROL_COUNT
} calc_help_control_t;

typedef struct {
    const char *label, *style, *icon;
    int key;
} calc_help_control_info_t;

static const calc_help_control_info_t controls[HELP_CONTROL_COUNT] = {
    [HELP_RPN      ] = {"RPN"      , "setting-indicator"     , NULL                      , -1},
    [HELP_INFIX    ] = {"INFIX"    , "setting-indicator"     , NULL                      , -1},
    [HELP_RAD      ] = {"RAD"      , "setting-indicator"     , NULL                      , -1},
    [HELP_DEG      ] = {"DEG"      , "setting-indicator"     , NULL                      , -1},
    [HELP_COG      ] = {"Settings" , "utility"               , "emblem-system-symbolic"  , -1},
    [HELP_ZERO     ] = {NULL       , "numeric"               , NULL                      , 25},
    [HELP_POINT    ] = {NULL       , "numeric"               , NULL                      , 26},
    [HELP_FIVE     ] = {NULL       , "numeric"               , NULL                      , 14},
    [HELP_SIX      ] = {NULL       , "numeric"               , NULL                      , 15},
    [HELP_SQRT     ] = {NULL       , "function"              , NULL                      , 11},
    [HELP_ONE      ] = {NULL       , "numeric"               , NULL                      , 19},
    [HELP_TWO      ] = {NULL       , "numeric"               , NULL                      , 20},
    [HELP_THREE    ] = {NULL       , "numeric"               , NULL                      , 21},
    [HELP_FOUR     ] = {NULL       , "numeric"               , NULL                      , 13},
    [HELP_PLUS     ] = {NULL       , "operator"              , NULL                      , 28},
    [HELP_TIMES    ] = {NULL       , "operator"              , NULL                      , 16},
    [HELP_EQUAL    ] = {NULL       , "operator"              , NULL                      , 35},
    [HELP_ENTER    ] = {"Enter↑"   , "operator"              , NULL                      , -1},
    [HELP_I        ] = {NULL       , "digit"                 , NULL                      , 30},
    [HELP_PI       ] = {NULL       , "pi-symbol"             , NULL                      , 24},
    [HELP_E        ] = {NULL       , "digit"                 , NULL                      , 31},
    [HELP_EE       ] = {NULL       , "exponent-control"      , NULL                      , 32},
    [HELP_SIGN     ] = {NULL       , "numeric"               , NULL                      , 27},
    [HELP_DIVIDE   ] = {NULL       , "operator"              , NULL                      , 10},
    [HELP_POWER    ] = {"yˣ"       , "operator"              , NULL                      , -1},
    [HELP_DUP      ] = {"Dup"      , "stack-control"         , NULL                      , -1},
    [HELP_SWAP     ] = {"Swap"     , "stack-control"         , NULL                      , -1},
    [HELP_DROP     ] = {"Drop"     , "stack-control"         , NULL                      , -1},
    [HELP_DOWN     ] = {"Roll ↓"   , "stack-control"         , NULL                      , -1},
    [HELP_UP       ] = {"Roll ↑"   , "stack-control"         , NULL                      , -1},
    [HELP_STACK    ] = {"Stack"    , "stack-control"         , NULL                      , -1},
    [HELP_INV      ] = {"Inv"      , "utility"               , NULL                      , -1},
    [HELP_HYP      ] = {"Hyp"      , "utility"               , NULL                      , -1},
    [HELP_FUNCTIONS] = {"ƒ(x)"     , "utility"               , NULL                      , -1},
    [HELP_FACTORIAL] = {NULL       , "function"              , NULL                      , 34},
    [HELP_PERCENT  ] = {NULL       , "representation-control", NULL                      , 29},
    [HELP_DEC      ] = {"Dec"      , "representation-control", NULL                      , -1},
    [HELP_FRAC     ] = {"Frac"     , "representation-control", NULL                      , -1},
    [HELP_A_OVER_B ] = {"a/b"      , "representation-control", NULL                      , -1},
    [HELP_MIXED    ] = {"a b/c"    , "representation-control", NULL                      , -1},
    [HELP_DMS      ] = {"° ′ ″"    , "representation-control", NULL                      , -1},
    [HELP_LESS     ] = {"−"        , "precision-step"        , NULL                      , -1},
    [HELP_MORE     ] = {"+"        , "precision-step"        , NULL                      , -1},
    [HELP_MS       ] = {"MS"       , "memory-control"        , NULL                      , -1},
    [HELP_MR       ] = {"MR"       , "memory-control"        , NULL                      , -1},
    [HELP_AC       ] = {"AC"       , "clear-control"         , NULL                      , -1},
    [HELP_COPY     ] = {"Copy"     , "copy-control"          , NULL                      , -1},
    [HELP_CANCEL   ] = {"Cancel"   , "utility"               , NULL                      , -1},
};

typedef struct {
    const char *text;
    unsigned count;
    calc_help_control_t controls[16];
} calc_help_section_t;

typedef struct {
    const calc_help_section_t *sections;
    unsigned count;
} calc_help_body_t;

static const calc_help_section_t topic_0[] = {
    {
        "Use the title-bar indicators to change entry mode and angle units. "
#ifdef MARS_CALC_PHONE_SERVER
        "Click the calculator icon at the top left to start or stop configured iPhone access. "
        "An outlined icon means access is running; its tooltip shows the action or an error. "
#endif
        "Open settings to choose button sounds, the skin and working precision.",
        5, {HELP_RPN, HELP_INFIX, HELP_RAD, HELP_DEG, HELP_COG}
    },
    {
        "Expression: 2 + (3 × 4) = 14.\n\n"
        "In Infix, this sequence gives 14. You can also press Enter to evaluate the input. Parentheses control "
        "grouping. After an answer, an operator continues the calculation and a digit starts a new entry.",
        6, {HELP_TWO, HELP_PLUS, HELP_THREE, HELP_TIMES, HELP_FOUR, HELP_EQUAL}
    },
    {
        "Expression: 2 + (3 × i) = 2 + 3i.\n\n"
        "In Infix, type 2+3i to enter a complex number. The imaginary unit is √(−1). These keys insert their "
        "symbols into the expression. The = key evaluates the expression and displays its numerical result at "
        "the selected precision. Constant identities are retained for precision changes.",
        3, {HELP_I, HELP_PI, HELP_E}
    },
    {
        "This sequence enters 1e-122, meaning 1 × 10⁻¹²². EE enters a power-of-ten exponent. In scientific "
        "notation, e introduces the power of ten; the sign key changes the exponent sign when the cursor is in "
        "the exponent.",
        6, {HELP_ONE, HELP_EE, HELP_ONE, HELP_TWO, HELP_TWO, HELP_SIGN}
    },
};

static const calc_help_section_t start_rpn_example = {
    "Expression: 2 + (3 × 4) = 14.\n\n"
    "In RPN, this sequence gives 14. Enter separates operands, and each operation commits any pending entry. "
    "Operators act immediately on the stack. Typing a new number starts a pending operand.",
    7, {HELP_TWO, HELP_ENTER, HELP_THREE, HELP_ENTER, HELP_FOUR, HELP_TIMES, HELP_PLUS}
};

static const calc_help_section_t start_rpn_complex = {
    "Expression: 2 + (3 × i) = 2 + 3i.\n\n"
    "In RPN, type 2 and press Enter↑. Type 3 and press Enter↑. Then press i, × and + to obtain 2+3i.",
    7, {HELP_TWO, HELP_ENTER, HELP_THREE, HELP_ENTER, HELP_I, HELP_TIMES, HELP_PLUS}
};

static const calc_help_section_t start_rpn_constants = {
    "In RPN, these keys push their numerical values onto the stack. Any pending entry is committed first. "
    "The imaginary unit is √(−1); constant identities are retained so increasing precision can recompute them.",
    3, {HELP_I, HELP_PI, HELP_E}
};

static const calc_help_section_t *const start_rpn[] = {
    [0] = &topic_0[0],
    [1] = &start_rpn_example,
    [2] = &start_rpn_complex,
    [3] = &start_rpn_constants,
    [4] = &topic_0[3],
};

static const calc_help_section_t topic_1[] = {
    {
        "Expression: 1 ÷ 2 = 0.5.\n\n"
        "RPN enters operands before their operation. This sequence gives 0.5. A pending entry is committed when "
        "an operation is pressed; another Enter is unnecessary. Enter with no pending entry duplicates X.",
        4, {HELP_ONE, HELP_ENTER, HELP_TWO, HELP_DIVIDE}
    },
    {
        "X is the top operand and Y is the next operand. Subtraction computes Y − X; division computes Y / X; the "
        "power button computes Y to the power X.",
        1, {HELP_POWER}
    },
    {
        "Duplicate X, exchange X and Y, remove X, rotate down or up, or keep the stack visible. Stack shows X "
        "at the bottom, Y above it, then Z, T and deeper operands. Scroll upwards to see earlier values. "
        "The Stack key changes background colour when enabled; press it again to hide the pane.",
        6, {HELP_DUP, HELP_SWAP, HELP_DROP, HELP_DOWN, HELP_UP, HELP_STACK}
    },
    {
        "The stack grid stays above the pinned entry/result pane while you enter numbers and calculate. Its enabled state "
        "survives AC and closing the calculator. Infix temporarily hides the pane; RPN restores it. "
        "Real and short complex values occupy one line; longer complex values use two, with the register name "
        "spanning both lines. Rows can become shorter, leaving a gap above Ans without shrinking the display. "
        "An italic i follows the imaginary number; a marker at the right appears only while that inline i is clipped. "
        "Unused T, Z, Y and X values remain blank. Up to four operands need no vertical "
        "scrollbar. Larger stacks also hide it while the rows fit, including when there is a gap above Ans; "
        "scroll upwards for older registers when the rows overflow. One horizontal scrollbar "
        "at the bottom moves stack and answer values together without moving their headers. Hold Shift and turn the "
        "mouse wheel anywhere within the display to scroll horizontally. The entry/result pane remains "
        "visible even when the answer duplicates X. X and Ans use the same precision and fit rule; Ans is "
        "slightly bolder and vertically centred, with its own fixed height. Fraction, percentage and DMS views change "
        "only Ans; every stack register keeps its normal decimal "
        "display. The compact display keeps the same height for entries, answers and errors. Typing in E "
        "does not shift the committed register labels. "
        "Switching between RPN and Infix retains the stack and each mode's unfinished entry. An Infix answer "
        "becomes X.",
        0, {0}
    },
};

static const calc_help_section_t entry_infix[] = {
    {
        "Expression: 2 + (3 × 4) = 14.\n\n"
        "Infix enters expressions in their usual mathematical order. Type 2+3*4 and press = or keyboard Enter "
        "to obtain 14. Multiplication precedes addition; parentheses change the grouping.",
        6, {HELP_TWO, HELP_PLUS, HELP_THREE, HELP_TIMES, HELP_FOUR, HELP_EQUAL}
    },
    {
        "Functions can be typed directly, for example sin(30) in DEG or sin(pi/6) in RAD. Type the parentheses "
        "and close each function argument before evaluating. Each interactive card has a centred Keyboard / Keypad "
        "switch for the two different input sequences, with one display after each key.",
        0, {0}
    },
    {
        "After an answer, typing a digit starts a new expression; an operator continues from the answer. "
        "Switching entry mode preserves the calculator's parked values and unfinished entry. Exploring this "
        "guide changes neither your calculation nor your settings.",
        0, {0}
    },
    {
        "Short complex answers fit on one line; longer answers use a line for each visible component. "
        "Purely imaginary answers omit the zero real part. Results are vertically centred, and the answer area's "
        "height stays fixed. "
        "Long entries and answers "
        "scroll horizontally without wrapping. Hold Shift and turn the mouse wheel anywhere within the display "
        "to reveal more digits, or use its bottom scrollbar.",
        0, {0}
    },
    {
        "A function always takes input that follows it. Click √x, type 0.5), then click = to obtain "
        "approximately 0.707106781187. After =, clicking √x starts a new sqrt( entry; click ans and ) to "
        "use the full previous answer, then = to evaluate. The x² button is an operator shortcut for ^2, "
        "so it follows ordinary precedence. AC leaves a blank display with the cursor at the beginning.",
        0, {0}
    },
};

static const calc_help_section_t topic_2[] = {
    {
        "Select inverse or hyperbolic trigonometric functions; select both for inverse hyperbolic functions. "
        "Angle units affect ordinary trigonometric inputs and inverse trigonometric answers. Hyperbolic functions "
        "are independent of DEG / RAD.",
        2, {HELP_INV, HELP_HYP}
    },
    {
        "Choose functions not already available on the visible keypad. The signature gives the argument order. In "
        "RPN, push arguments from left to right: the final argument is X. In Infix, functions can also be typed "
        "directly.",
        1, {HELP_FUNCTIONS}
    },
    {
        "The Function reference explains every catalogue name and alias, including functions on the keypad. "
        "Search by name, keypad caption, description or mathematical family. Enlarging the calculator reveals "
        "additional functions and named constants while keeping related keys together.",
        0, {0}
    },
    {
        "Use the integer factorial for non-negative integers and Γ(x+1) otherwise. Oversized integer results "
        "become floating-point values with 6656 stored bits, matching the slider maximum, to keep "
        "results and saved session manageable. Only the chosen precision is displayed; the additional "
        "stored digits supply guard precision. Higher custom precision is retained. Excess integer digits are "
        "discarded; increasing precision "
        "recomputes the result from its original operations. Special-function inverses "
        "select particular branches; they do not enumerate every possible root. normal_inv converts cumulative "
        "standard-normal probability to a z value; normal_pdfinv inverts density.",
        1, {HELP_FACTORIAL}
    },
};

static const calc_help_section_t topic_3[] = {
    {
        "Entering a fraction\n\n"
        "Type the numerator, click a/b, then type the denominator. For one half, click 1, a/b, 2. "
        "After both fields are entered, the button shows a b/c, with a full-sized whole-part letter a and "
        "smaller b/c, offering mixed-number entry. Ctrl+/ inserts the same fraction separator. "
        "For two thirds, 2, a/b, 3 shows ⅔. An operator can finish the entry directly. "
        "See Mixed numbers below for a whole part followed by a fraction. The fraction is exact and can be used "
        "with arithmetic and functions. Ordinary division also works, but the fraction separator lets you enter "
        "both parts as one operand.",
        3, {HELP_ONE, HELP_A_OVER_B, HELP_TWO}
    },
    {
        "RPN fraction calculation: 1/2 + 1/3 = 5/6\n\n"
        "Click AC, then 1, a/b, 2 and Enter↑ to put one half in X. Enter 1, a/b, 3 and click +; "
        "the addition commits the pending one third, so another Enter↑ is unnecessary. Click Frac to see ⅚. "
        "Continue with 6 and × to obtain 5. The calculation uses the exact fractions even when Ans shows a decimal.",
        12, {HELP_AC, HELP_ONE, HELP_A_OVER_B, HELP_TWO, HELP_ENTER, HELP_ONE,
             HELP_A_OVER_B, HELP_THREE, HELP_PLUS, HELP_FRAC, HELP_SIX, HELP_TIMES}
    },
    {
        "Mixed numbers in RPN: one and two thirds\n\n"
        "Mixed fractions combine a whole number and a proper fraction: 1⅔ means 1 + 2/3. "
        "Start with a/b; after the first two fields, the key changes to a b/c. "
        "Click 1, a/b, 2, a b/c and 3 to enter 1⅔ as one operand. The mixed-number key changes the "
        "unfinished fraction into a mixed number; Enter↑ commits it. There is no final a/b press. "
        "Ctrl+/ works identically. Other fractions use raised and lowered digits, for example 1¹²⁄₃₅. "
        "Backspace edits the final denominator digit, even when the fraction occupies one symbol. "
        "Enter↑ or a function commits the operand and resets the entry cue for the next number. "
        "You can also paste 1⅔. Frac displays the committed exact value as 1⅔.",
        8, {HELP_AC, HELP_ONE, HELP_A_OVER_B, HELP_TWO, HELP_MIXED, HELP_THREE, HELP_ENTER, HELP_FRAC}
    },
    {
        "Calculate with mixed fractions: 1⅔ + 2⅓ = 4\n\n"
        "Click AC, then 1, a/b, 2, a b/c, 3 and Enter↑ to commit 1⅔. "
        "Enter 2, a/b, 1, a b/c and 3, then click +. The addition commits the second mixed number "
        "and gives 4; no extra Enter↑ is needed. The whole and fractional parts form one exact operand.",
        13, {HELP_AC, HELP_ONE, HELP_A_OVER_B, HELP_TWO, HELP_MIXED, HELP_THREE, HELP_ENTER,
             HELP_TWO, HELP_A_OVER_B, HELP_ONE, HELP_MIXED, HELP_THREE, HELP_PLUS}
    },
    {
        "Display an exact fraction or a convincing rational approximation, then return to decimal. For example, "
        "1/2 + 1/3 can display as ⅚; 5/3 displays as 1⅔ and -17/6 as -2⅚. Whole numbers omit the fractional part. "
        "Each complex component is treated separately. A repeating decimal must continue through the selected precision; an "
        "abruptly truncated repeat is not treated as infinite. Unsuitable large approximations remain decimal.",
        2, {HELP_FRAC, HELP_DEC}
    },
    {
        "Display 0.5 as 50%, or 0.355 as 35.5%, then return to decimal. Percentage presentation does not divide "
        "the stored value by 100. Percentages pasted as literals, such as 50%, have the numerical value 0.5.",
        2, {HELP_PERCENT, HELP_DEC}
    },
    {
        "Display degrees, minutes and seconds, then return to the original decimal angle unit. In RAD mode the "
        "angle is converted to degrees first. Both views use the original stored angle; changing presentation "
        "does not change its value or unit. An exact ⅔ in DEG displays as 0°40′00″. "
        "The same ⅔ in RAD displays as approximately 38°11′49.870831″ (seconds rounded to six decimal places "
        "here); the button uses your selected precision. The stored fraction remains exactly 2/3.",
        2, {HELP_DMS, HELP_DEC}
    },
    {
        "RPN example — select RAD first.\n\n"
        "π/6 radians = 30°00′00″. Click AC, π, 6 and ÷ to form the angle, then ° ′ ″ to see its DMS form. "
        "The division button commits the pending 6, so Enter↑ is unnecessary. The same button now reads Dec; "
        "click it to restore π/6 as a decimal number of radians.",
        6, {HELP_AC, HELP_PI, HELP_SIX, HELP_DIVIDE, HELP_DMS, HELP_DEC}
    },
};

static const calc_help_section_t topic_4[] = {
    {
        "The title bar reports selected significant decimal digits and binary bits. Move to the previous or next "
        "offered precision, or open settings for the slider and custom bits/digits entry.",
        3, {HELP_LESS, HELP_MORE, HELP_COG}
    },
    {
        "The calculator uses extra working precision internally and displays the selected precision. Increasing "
        "precision replays the saved calculation, including constants such as π, rather than padding an old "
        "answer. Reducing precision rounds approximate stored values and unfinished numerical entry appropriately. "
        "Large integers use scientific notation at the selected display precision. Within the exact-storage limit, "
        "their complete values remain exact for arithmetic, saved sessions and Copy. Oversized integer results "
        "instead retain a 6656-bit floating mantissa, or a higher custom precision; the surplus stored digits "
        "provide guards beyond the chosen display precision.",
        0, {0}
    },
    {
        "Try dragging the thumb or clicking either side of it in the practice slider above. Clicking moves one "
        "offered step; dragging selects along its numerical bit axis. This demonstration does not change your "
        "calculator. To change working precision, open the calculator's Settings and use its Working precision "
        "slider or custom bits/digits entry. The slider ends at 6656 bits. Larger custom values remain valid: "
        "the title-bar + does nothing above the limit, and − first returns to 6656 bits.",
        0, {0}
    },
    {
        "Replay retains the calculation history across RPN and Infix, stack operations and memory. Typed literals "
        "retain the digits originally entered; extra precision cannot invent missing input digits. All Clear "
        "starts a new replay list and discards the previous calculation.",
        3, {HELP_MS, HELP_MR, HELP_AC}
    },
};

static const calc_help_section_t topic_5[] = {
    {
        "Store the current answer, recall it, or start a fresh calculation. All Clear clears answers, the RPN "
        "stack, memory, Undo, Redo and the replay list.",
        3, {HELP_MS, HELP_MR, HELP_AC}
    },
    {
        "Copy the complete entry or exact value in parseable syntax. Ctrl+C copies selected text, or performs the "
        "same complete copy when nothing is selected. On mobile, tap the Ans label to copy; it briefly shows Copied "
        "after success. Swipe the digits to scroll. The expand "
        "button opens a full-screen answer with precision steps and a return button. The mobile keypad replaces "
        "Copy with the x-th-root key. Complex numbers use a coefficient directly before i, without extra parentheses "
        "or a multiplication sign. Exact fractions and stored digits are retained. Ctrl+Z "
        "restores the preceding transaction; Ctrl+Shift+Z or Ctrl+Y redoes it. Up to sixteen transactions are "
        "retained. Switching RPN/Infix preserves both directions without becoming a transaction. A successful "
        "new transaction discards Redo. Both Undo and Redo are retained after closing and reopening the calculator.",
        1, {HELP_COPY}
    },
    {
        "Escape closes a menu, dismisses a diagnostic, discards a pending entry or cancels a "
        "calculation. Errors preserve the preceding committed values. Typing starts a new entry after an error.",
        0, {0}
    },
    {
        "This button appears inside the display only if a calculation lasts at least half a second. Escape can "
        "cancel immediately. Neither cancellation nor an error commits a partly completed transaction.",
        1, {HELP_CANCEL}
    },
};

static const calc_help_section_t topic_7[] = {
    {
        "The calculator remembers entry mode, angle unit, precision, skin, button sounds and window size. It also saves the RPN "
        "stack, Infix answer and unfinished entries, memory, display presentation and the replay history, so you "
        "can continue after reopening.",
        0, {0}
    },
    {
        "Session saves replace the preceding file transactionally. An interrupted save retains the preceding "
        "complete saved state rather than a partially written file. Very recent work may be absent if power is "
        "lost before a save completes.",
        0, {0}
    },
    {
        "Clear the calculation and memory together. A precision change replays the retained session, including "
        "remembered constant identities. Switching entry mode does not discard the other mode's state.",
        1, {HELP_AC}
    },
};

static const calc_help_body_t bodies[] = {
    [CALC_HELP_USAGE          ] = {NULL,    0},
    [CALC_HELP_START          ] = {topic_0, 4},
    [CALC_HELP_SEQUENCE            ] = {topic_1, 4},
    [CALC_HELP_FUNCTIONS      ] = {topic_2, 4},
    [CALC_HELP_REPRESENTATIONS] = {topic_3, G_N_ELEMENTS(topic_3)},
    [CALC_HELP_PRECISION      ] = {topic_4, 4},
    [CALC_HELP_MEMORY         ] = {topic_5, 4},
    [CALC_HELP_SHORTCUTS      ] = {NULL,    0},
    [CALC_HELP_SESSIONS       ] = {topic_7, 3},
};

static const calc_help_section_t functions_infix = {
    "Choose functions not already available on the visible keypad. Type the shown function call with your values "
    "in the stated argument order, close its parentheses, then press = or keyboard Enter. A function button "
    "always inserts its name and opening parenthesis for following input, even after =. To take the square root "
    "of a previous answer, click √x, ans, ), =. Arithmetic operators, postfix ! and the x² shortcut (^2) "
    "use ordinary precedence; they never insert grouping automatically. All Clear leaves a blank entry with "
    "the cursor at the beginning.",
    1, {HELP_FUNCTIONS}
};
static const calc_help_section_t precision_infix = {
    "Replay retains expressions, calculations and memory. Typed literals retain the digits originally entered; "
    "extra precision cannot invent missing input digits. All Clear starts a new replay list and discards the "
    "previous calculation.",
    3, {HELP_MS, HELP_MR, HELP_AC}
};
static const calc_help_section_t memory_infix_clear = {
    "Store the current answer, recall it, or start a fresh calculation. All Clear clears answers, stored "
    "calculation state, memory, Undo, Redo and the replay list.",
    3, {HELP_MS, HELP_MR, HELP_AC}
};
static const calc_help_section_t memory_infix_escape = {
    "Escape closes a menu, dismisses a diagnostic, discards a pending entry or cancels a calculation. Errors "
    "preserve the preceding committed values. Typing starts a new entry after an error.",
    0, {0}
};
static const calc_help_section_t sessions_infix = {
    "The calculator remembers entry mode, angle unit, precision, skin, button sounds and window size. It also saves the answer, "
    "unfinished entries, memory, display presentation and the replay history, so you can continue after reopening.",
    0, {0}
};

static const calc_help_section_t dms_infix_example = {
    "Infix example — select DEG first.\n\n"
    "36.45345524° = 36°27′12.438864″. Click the illustrated digit and decimal-point buttons, then = and ° ′ ″. "
    "Seconds are displayed to six decimal places. The same button now reads Dec; click it to restore 36.45345524 "
    "as a decimal number of degrees.",
    15, {HELP_AC, HELP_THREE, HELP_SIX, HELP_POINT, HELP_FOUR, HELP_FIVE, HELP_THREE, HELP_FOUR,
         HELP_FIVE, HELP_FIVE, HELP_TWO, HELP_FOUR, HELP_EQUAL, HELP_DMS, HELP_DEC}
};

static const calc_help_section_t fraction_infix_example = {
    "Infix fraction calculation: 1/2 + 1/3 = 5/6\n\n"
    "Click AC, then 1, a/b, 2, +, 1, a/b, 3 and =. Click Frac to see ⅚. "
    "Continue with ×, 6 and = to obtain 5. Fractions remain exact throughout the calculation; "
    "you do not need to retype their decimal expansions.",
    13, {HELP_AC, HELP_ONE, HELP_A_OVER_B, HELP_TWO, HELP_PLUS, HELP_ONE,
         HELP_A_OVER_B, HELP_THREE, HELP_EQUAL, HELP_FRAC, HELP_TIMES, HELP_SIX, HELP_EQUAL}
};

static const calc_help_section_t fraction_infix_mixed = {
    "Mixed numbers in Infix: one and two thirds\n\n"
    "Mixed fractions combine a whole number and a proper fraction: 1⅔ means 1 + 2/3. "
    "Start with a/b; after the first two fields, the key changes to a b/c. "
    "Click 1, a/b, 2, a b/c and 3: the entry reads 1⅔. Click = to evaluate it; a third separator is "
    "unnecessary. The second separator turns the first two fields into a whole part and numerator. "
    "Ctrl+/ is the keyboard equivalent. Fractions without a single symbol use raised and lowered digits, "
    "for example 1¹²⁄₃₅. An operator resets the key to a/b for the next operand. "
    "You can also paste 1⅔ or type 1+2/3. Frac displays the exact answer as 1⅔.",
    8, {HELP_AC, HELP_ONE, HELP_A_OVER_B, HELP_TWO, HELP_MIXED, HELP_THREE, HELP_EQUAL, HELP_FRAC}
};

static const calc_help_section_t fraction_infix_mixed_calculation = {
    "Calculate with mixed fractions: 1⅔ + 2⅓ = 4\n\n"
    "Click AC, then 1, a/b, 2, a b/c, 3, +, 2, a/b, 1, a b/c, 3 and =. "
    "The unfinished expression reads 1⅔+2⅓; equals gives 4. "
    "Each mixed number is one exact operand, so no additional parentheses or decimal conversion are needed.",
    13, {HELP_AC, HELP_ONE, HELP_A_OVER_B, HELP_TWO, HELP_MIXED, HELP_THREE, HELP_PLUS,
         HELP_TWO, HELP_A_OVER_B, HELP_ONE, HELP_MIXED, HELP_THREE, HELP_EQUAL}
};

static const calc_help_section_t *const representations_infix_sections[] = {
    &topic_3[0], &fraction_infix_example, &fraction_infix_mixed, &fraction_infix_mixed_calculation,
    &topic_3[4], &topic_3[5], &topic_3[6], &dms_infix_example
};
static const calc_help_section_t *const functions_infix_sections[] = {
    &topic_2[0], &functions_infix, &topic_2[2], &topic_2[3]
};
static const calc_help_section_t *const precision_infix_sections[] = {
    &topic_4[0], &topic_4[1], &topic_4[2], &precision_infix
};
static const calc_help_section_t *const memory_infix_sections[] = {
    &memory_infix_clear, &topic_5[1], &memory_infix_escape, &topic_5[3]
};
static const calc_help_section_t *const sessions_infix_sections[] = {
    &sessions_infix, &topic_7[1], &topic_7[2]
};
static const struct {
    const calc_help_section_t *const *sections;
    unsigned count;
} infix_overrides[G_N_ELEMENTS(bodies)] = {
    [CALC_HELP_REPRESENTATIONS] = {representations_infix_sections, G_N_ELEMENTS(representations_infix_sections)},
    [CALC_HELP_FUNCTIONS] = {functions_infix_sections, 4},
    [CALC_HELP_PRECISION] = {precision_infix_sections, 4},
    [CALC_HELP_MEMORY   ] = {memory_infix_sections,    4},
    [CALC_HELP_SESSIONS ] = {sessions_infix_sections,  3},
};

static const char *calc_help_control_label(const calc_help_control_info_t *control)
{
    return control->key < 0 ? control->label : calc_keypad_key((size_t)control->key, false)->label;
}

static unsigned calc_help_section_count(unsigned index, bool rpn)
{
    if (index == CALC_HELP_SEQUENCE && !rpn) return G_N_ELEMENTS(entry_infix);
    if (!rpn && infix_overrides[index].sections) return infix_overrides[index].count;
    return index == CALC_HELP_START && rpn ? G_N_ELEMENTS(start_rpn) : bodies[index].count;
}

static const calc_help_section_t *calc_help_section(unsigned index, unsigned section, bool rpn)
{
    if (index == CALC_HELP_SEQUENCE && !rpn) return &entry_infix[section];
    if (!rpn && infix_overrides[index].sections) return infix_overrides[index].sections[section];
    return index == CALC_HELP_START && rpn ? start_rpn[section] : &bodies[index].sections[section];
}

/* Reuse the actual keypad's semantic CSS classes without adding an interactive calculator action. */
GtkWidget *calc_help_key_new(const char *caption, const char *style)
{
    GtkWidget *label = gtk_label_new(NULL);
    calc_fraction_key_label(GTK_LABEL(label), caption);
    gtk_widget_add_css_class(label, "key");
    gtk_widget_add_css_class(label, "help-control");
    if (style) gtk_widget_add_css_class(label, style);
    gtk_widget_set_halign(label, GTK_ALIGN_START);
    gtk_widget_set_valign(label, GTK_ALIGN_CENTER);
    gtk_widget_set_focusable(label, false);
    return label;
}

static GtkWidget *calc_help_controls_new(const calc_help_section_t *section)
{
    GtkWidget *flow = gtk_flow_box_new();
    gtk_widget_add_css_class(flow, "help-controls");
    gtk_flow_box_set_selection_mode(GTK_FLOW_BOX(flow), GTK_SELECTION_NONE);
    /* GTK 4.14 reports only one key's natural width when the minimum is one, even for a longer row.
     * Request a pair for multi-key illustrations so START alignment keeps compact rows and wraps correctly. */
    gtk_flow_box_set_min_children_per_line(GTK_FLOW_BOX(flow), MIN(section->count, 2));
    gtk_flow_box_set_max_children_per_line(GTK_FLOW_BOX(flow), section->count);
    gtk_flow_box_set_column_spacing(GTK_FLOW_BOX(flow), 4);
    gtk_flow_box_set_row_spacing(GTK_FLOW_BOX(flow), 6);
    gtk_widget_set_halign(flow, GTK_ALIGN_START);
    for (unsigned i = 0; i < section->count; ++i) {
        const calc_help_control_info_t *control = &controls[section->controls[i]];
        GtkWidget *key;
        if (control->icon) {
            key = calc_header_menu_new(control->icon, control->label);
            GMenu *menu = g_menu_new();
            gtk_menu_button_set_menu_model(GTK_MENU_BUTTON(key), G_MENU_MODEL(menu));
            g_object_unref(menu);
            gtk_widget_set_name(key, "marscalc-help-cog");
            gtk_accessible_update_property(GTK_ACCESSIBLE(key), GTK_ACCESSIBLE_PROPERTY_LABEL, control->label, -1);
        } else if (!strcmp(control->style, "setting-indicator") || !strcmp(control->style, "precision-step")) {
            key = calc_header_indicator_new(control->label, !strcmp(control->style, "precision-step"));
        } else {
            key = calc_help_key_new(calc_help_control_label(control), control->style);
            if (section->controls[i] == HELP_FUNCTIONS) {
                GtkWidget *menu = gtk_box_new(GTK_ORIENTATION_HORIZONTAL, 6);
                gtk_widget_remove_css_class(key, "key");
                gtk_widget_remove_css_class(key, "help-control");
                gtk_widget_add_css_class(menu, "key");
                gtk_widget_add_css_class(menu, "utility");
                gtk_widget_add_css_class(menu, "help-control");
                gtk_box_append(GTK_BOX(menu), key);
                gtk_box_append(GTK_BOX(menu), gtk_image_new_from_icon_name("pan-down-symbolic"));
                key = menu;
            }
        }
        gtk_widget_set_can_focus(key, false);
        gtk_widget_set_can_target(key, false);
        gtk_flow_box_insert(GTK_FLOW_BOX(flow), key, -1);
        GtkWidget *child = gtk_widget_get_parent(key);
        gtk_widget_set_focusable(child, false);
        gtk_widget_set_can_target(child, false);
    }
    return flow;
}

static void calc_help_precision_demo_changed(GtkRange *range, gpointer data)
{
    unsigned bits = mars_precision_slider_bits(gtk_range_get_value(range));
    g_object_set_data(G_OBJECT(range), "calc-precision-bits", GUINT_TO_POINTER(bits));
    char *text = g_strdup_printf("Practice only: %u digits / %u bits", mars_precision_digits(bits), bits);
    gtk_label_set_text(GTK_LABEL(data), text);
    g_free(text);
}

static GtkWidget *calc_help_precision_demo_new(void)
{
    GtkWidget *box = gtk_box_new(GTK_ORIENTATION_VERTICAL, 6);
    GtkWidget *readout = gtk_label_new(NULL);
    gtk_widget_set_name(readout, "marscalc-help-precision-readout");
    gtk_label_set_xalign(GTK_LABEL(readout), 0);
    gtk_label_set_wrap(GTK_LABEL(readout), true);
    gtk_box_append(GTK_BOX(box), readout);
    GtkWidget *scale = calc_settings_precision_new(1024);
    gtk_widget_set_name(scale, "marscalc-help-precision-slider");
    gtk_widget_set_hexpand(scale, true);
    calc_header_tooltip(scale, "Practise precision steps and dragging here; your calculator is unchanged");
    gtk_accessible_update_property(GTK_ACCESSIBLE(scale), GTK_ACCESSIBLE_PROPERTY_LABEL,
                                   "Practice precision slider; does not change calculator precision", -1);
    g_signal_connect_object(scale, "value-changed", G_CALLBACK(calc_help_precision_demo_changed), readout, 0);
    calc_help_precision_demo_changed(GTK_RANGE(scale), readout);
    gtk_box_append(GTK_BOX(box), scale);
    return box;
}

/* Construct ordinary Help pages from the same labelled sections used by search. */
GtkWidget *calc_help_topic_new(unsigned index, bool rpn, bool degrees)
{
    if (index == CALC_HELP_USAGE) return calc_help_usage_new(rpn);
    if (index >= G_N_ELEMENTS(bodies) || !bodies[index].sections) return NULL;
    GtkWidget *box = gtk_box_new(GTK_ORIENTATION_VERTICAL, 18);
    if (index == CALC_HELP_START) gtk_widget_set_name(box, "marscalc-help-start");
    if (index == CALC_HELP_REPRESENTATIONS) gtk_widget_set_name(box, "marscalc-help-representations");
    unsigned count = calc_help_section_count(index, rpn);
    for (unsigned i = 0; i < count; ++i) {
        const calc_help_section_t *section = calc_help_section(index, i, rpn);
        GtkWidget *block = gtk_box_new(GTK_ORIENTATION_VERTICAL, 8);
        if (section->count) gtk_box_append(GTK_BOX(block), calc_help_controls_new(section));
        if (index == CALC_HELP_PRECISION && i == 2)
            gtk_box_append(GTK_BOX(block), calc_help_precision_demo_new());
        GtkWidget *label = gtk_label_new(section->text);
        gtk_label_set_xalign(GTK_LABEL(label), 0);
        gtk_label_set_wrap(GTK_LABEL(label), true);
        gtk_label_set_selectable(GTK_LABEL(label), true);
        gtk_box_append(GTK_BOX(block), label);
        gtk_box_append(GTK_BOX(box), block);
    }
    if (index == CALC_HELP_SEQUENCE) {
        GtkWidget *lessons = calc_help_sequence_new(rpn, degrees);
        g_object_set_data(G_OBJECT(box), "calc-sequence-lessons", lessons);
        gtk_box_append(GTK_BOX(box), lessons);
    }
    return box;
}

/* Assemble the prose and actual visible key captions for the controller's single search-folding pass. */
char *calc_help_topic_search(unsigned index, bool rpn, bool degrees)
{
    if (index == CALC_HELP_USAGE) return calc_help_usage_search(rpn);
    if (index >= G_N_ELEMENTS(bodies) || !bodies[index].sections) return g_strdup("");
    GString *text = g_string_new(NULL);
    unsigned count = calc_help_section_count(index, rpn);
    for (unsigned i = 0; i < count; ++i) {
        const calc_help_section_t *section = calc_help_section(index, i, rpn);
        g_string_append_printf(text, "\n%s", section->text);
        for (unsigned j = 0; j < section->count; ++j) {
            const calc_help_control_info_t *control = &controls[section->controls[j]];
            g_string_append_printf(text, "\n%s", calc_help_control_label(control));
        }
    }
    if (index == CALC_HELP_SEQUENCE) {
        char *walkthrough = calc_help_sequence_search(rpn, degrees);
        g_string_append(text, walkthrough);
        g_free(walkthrough);
    }
    return g_string_free(text, false);
}
