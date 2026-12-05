/**
 * @file calc_infix_tutorial.c
 * @brief Independent single-display teaching traces for Infix keyboard and actual calculator-keypad entry.
 *
 * The offline guide and native README checks share these prefix snapshots. AC clears the illustrated display,
 * keyboard characters and keypad insertion fragments extend the source; Enter or = reveals the expected result. This module
 * performs no mathematical parsing or evaluation; ordinary calculator tests independently evaluate the final
 * expression. Keyboard input is bounded printable ASCII; keypad records use actual Unicode button captions.
 */
#include <stdlib.h>
#include <string.h>

#include "string-t.h"
#define MARS_SHARED_CALC_INTERNAL_ACCESS
#include "calc_tutorial_internal.h"

struct _calc_infix_trace_t {
    size_t count;
    calc_infix_step_t *steps;
    string_t **displays;
};

/* Release every independently owned display, including partially constructed traces. */
void calc_infix_trace_free(calc_infix_trace_t *trace)
{
    if (!trace) return;
    if (trace->displays)
        for (size_t i = 0; i < trace->count; ++i) string_free(trace->displays[i]);
    free(trace->displays);
    free(trace->steps);
    free(trace);
}

/* Produce literal keyboard snapshots; only the ordinary calculator evaluates their final source in checks. */
calc_infix_trace_t *calc_infix_trace_new(const char *input, const char *answer)
{
    if (!input || !*input || !answer || !*answer) return NULL;
    size_t length = strnlen(input, 1025);
    if (length > 1024) return NULL;
    for (size_t i = 0; i < length; ++i)
        if ((unsigned char)input[i] < 32 || (unsigned char)input[i] > 126) return NULL;
    calc_infix_trace_t *trace = calloc(1, sizeof *trace);
    if (!trace) return NULL;
    trace->count = length + 3;
    trace->steps = calloc(trace->count, sizeof *trace->steps);
    trace->displays = calloc(trace->count, sizeof *trace->displays);
    string_t *source = string_new_with(input);
    bool ok = trace->steps && trace->displays && source;
    for (size_t i = 0; ok && i < trace->count; ++i) {
        calc_infix_step_t *step = &trace->steps[i];
        if (!i) {
            strcpy(step->key, "Ctrl+A");
            step->action = CALC_INFIX_SELECT;
            step->note = "Click the calculator's display, then hold Ctrl and press A to select its current text.";
            trace->displays[i] = string_new_with("Current entry (selected)");
        } else if (i == 1) {
            strcpy(step->key, "Backspace");
            step->action = CALC_INFIX_CLEAR;
            step->note = "Delete the selected text. Stored memory is unchanged.";
            trace->displays[i] = string_new();
        } else if (i + 1 == trace->count) {
            strcpy(step->key, "Enter");
            step->action = CALC_INFIX_EVALUATE;
            step->note = "Press Enter on your keyboard to evaluate the complete expression.";
            trace->displays[i] = string_new_with(answer);
        } else {
            step->key[0] = input[i - 2];
            step->action = CALC_INFIX_TYPE;
            step->input = step->key;
            step->note = "Type this character into the display. The expression is not evaluated yet.";
            trace->displays[i] = string_substr(source, 0, i - 1);
        }
        ok = trace->displays[i] != NULL;
        if (ok) step->display = string_c_str(trace->displays[i]);
    }
    string_free(source);
    if (!ok) { calc_infix_trace_free(trace); return NULL; }
    return trace;
}

typedef struct {
    const char *key, *input, *style;
} calc_infix_key_t;

/* Actual permanent keys; x² inserts ^2 and every named function opens a call for following input. */
static const calc_infix_key_t precedence_keys[] = {
    {"2", "2", "numeric"},
    {"+", "+", "operator"},
    {"3", "3", "numeric"},
    {"×", "*", "operator"},
    {"4", "4", "numeric"},
};

static const calc_infix_key_t complex_open[] = {
    {"(", "(", "digit"},
    {"(", "(", "digit"},
    {"2", "2", "numeric"},
    {"+", "+", "operator"},
    {"3", "3", "numeric"},
    {"×", "*", "operator"},
    {"i", "i", "digit"},
    {")", ")", "digit"},
    {"x²", "^2", "function"},
    {"+", "+", "operator"},
    {"√x", "sqrt(", "function"},
    {"5", "5", "numeric"},
    {"x²", "^2", "function"},
    {"+", "+", "operator"},
    {"1", "1", "numeric"},
    {"2", "2", "numeric"},
    {"x²", "^2", "function"},
    {")", ")", "digit"},
    {"×", "*", "operator"},
    {"sin", "sin(", "function"},
};

static const calc_infix_key_t degree_keys[] = {
    {"3", "3", "numeric"},
    {"0", "0", "numeric"},
};

static const calc_infix_key_t radian_keys[] = {
    {"π", "π", "pi-symbol"},
    {"÷", "/", "operator"},
    {"6", "6", "numeric"},
};

static const calc_infix_key_t complex_close[] = {
    {")", ")", "digit"},
    {")", ")", "digit"},
    {"÷", "/", "operator"},
    {"(", "(", "digit"},
    {"(", "(", "digit"},
    {"1", "1", "numeric"},
    {"−", "-", "operator"},
    {"i", "i", "digit"},
    {")", ")", "digit"},
    {"×", "*", "operator"},
    {"(", "(", "digit"},
    {"2", "2", "numeric"},
    {"+", "+", "operator"},
    {"i", "i", "digit"},
    {")", ")", "digit"},
    {")", ")", "digit"},
    {"+", "+", "operator"},
    {"ln", "ln(", "function"},
    {"e", "e", "digit"},
    {"x²", "^2", "function"},
    {")", ")", "digit"},
};

/* Concatenate authored keypad fragments; these records never parse or evaluate mathematical expressions. */
calc_infix_trace_t *calc_infix_keypad_trace_new(size_t index, bool degrees)
{
    const calc_tutorial_t *lesson = calc_tutorial_at(index, degrees);
    if (!lesson) return NULL;
    const calc_infix_key_t *angle = degrees ? degree_keys : radian_keys;
    size_t opening = index ? sizeof complex_open / sizeof *complex_open :
                             sizeof precedence_keys / sizeof *precedence_keys;
    size_t middle = index ? (degrees ? sizeof degree_keys / sizeof *degree_keys :
                                      sizeof radian_keys / sizeof *radian_keys) : 0;
    size_t closing = index ? sizeof complex_close / sizeof *complex_close : 0;
    calc_infix_trace_t *trace = calloc(1, sizeof *trace);
    if (!trace) return NULL;
    trace->count = opening + middle + closing + 2;
    trace->steps = calloc(trace->count, sizeof *trace->steps);
    trace->displays = calloc(trace->count, sizeof *trace->displays);
    string_t *source = string_new();
    bool ok = trace->steps && trace->displays && source;
    for (size_t i = 0; ok && i < trace->count; ++i) {
        calc_infix_step_t *step = &trace->steps[i];
        if (!i) {
            strcpy(step->key, "AC");
            step->action = CALC_INFIX_CLEAR;
            step->style = "clear-control";
            step->note = "Click AC on the calculator keypad to start afresh; stored memory is also cleared.";
            trace->displays[i] = string_new();
        } else if (i + 1 == trace->count) {
            strcpy(step->key, "=");
            step->action = CALC_INFIX_EVALUATE;
            step->style = "operator";
            step->note = "Click = on the calculator keypad to evaluate the complete expression.";
            trace->displays[i] = string_new_with(lesson->answer);
        } else {
            size_t at = i - 1;
            const calc_infix_key_t *key = at < opening ? (index ? &complex_open[at] : &precedence_keys[at]) :
                                          at < opening + middle ? &angle[at - opening] :
                                                                  &complex_close[at - opening - middle];
            strcpy(step->key, key->key);
            step->action = CALC_INFIX_KEYPAD;
            step->input = key->input;
            step->style = key->style;
            step->note = "Click this button on the calculator keypad; do not type its caption.";
            if (!strcmp(key->key, "π") || !strcmp(key->key, "e") || !strcmp(key->key, "i"))
                step->note = "Click the constant key. Its symbol stays in the expression; = gives the numerical result.";
            else if (!strcmp(key->key, "√x") || !strcmp(key->key, "sin") || !strcmp(key->key, "ln"))
                step->note = "Click the function key; it inserts the function name and opening parenthesis in one press.";
            if (!strcmp(key->key, "x²"))
                step->note = "Click x² to insert ^2. Ordinary power precedence applies; use parentheses to group a base.";
            ok = string_append_cstr(source, key->input) >= 0;
            trace->displays[i] = string_clone(source);
        }
        ok = trace->displays[i] && ok;
        if (ok) step->display = string_c_str(trace->displays[i]);
    }
    string_free(source);
    if (!ok) { calc_infix_trace_free(trace); return NULL; }
    return trace;
}

/* Return the fixed trace length without reading or changing a calculator. */
size_t calc_infix_trace_count(const calc_infix_trace_t *trace)
{
    return trace ? trace->count : 0;
}

/* Borrow one immutable snapshot by direct index. */
const calc_infix_step_t *calc_infix_trace_step(const calc_infix_trace_t *trace, size_t index)
{
    return trace && index < trace->count ? &trace->steps[index] : NULL;
}
