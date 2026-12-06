/**
 * @file calc_help_formula.c
 * @brief Native fraction and superscript illustrations for Marscalc Help lessons and practice questions.
 *
 * Builds themed GTK rows and stacked fractions from immutable authored presentation records. Nested
 * expressions retain their mathematical grouping, while long formulas use one horizontal scrollbar.
 * This renderer performs no expression parsing or evaluation and introduces no numerical dependencies.
 */
#include <gtk/gtk.h>

#define MARS_SHARED_CALC_INTERNAL_ACCESS
#include "calc_tutorial_internal.h"
#define MARS_CALC_INTERNAL_ACCESS
#include "calc_help_formula_internal.h"

typedef enum { FORMULA_TEXT, FORMULA_MARKUP, FORMULA_ROW, FORMULA_FRACTION } calc_formula_kind_t;

typedef struct _calc_formula_t {
    calc_formula_kind_t kind;
    const char *text;
    const struct _calc_formula_t *first, *second;
} calc_formula_t;

/* These indices describe presentation structure, independently of the calculator's numerical evaluation. */
enum {
    QUOTIENT_NUM, QUOTIENT_DEN, QUOTIENT,
    BRANCHES_NUM, BRANCHES_DEN, BRANCHES,
    POWERS_NUM, POWERS_DEN, POWERS,
    MIXED_NUM_DEG, MIXED_NUM_RAD, MIXED_DEN, MIXED_DEG, MIXED_RAD, MIXED_LOG, MIXED_SUM_DEG, MIXED_SUM_RAD,
    FINAL_LOG, FINAL_NUM, FINAL_ROOT, FINAL_SIN_DEG, FINAL_SIN_RAD, FINAL_RATIO_DEG, FINAL_RATIO_RAD,
    FINAL_LOG10, FINAL_DEN_DEG, FINAL_DEN_RAD, FINAL_DEG, FINAL_RAD
};

static const calc_formula_t formulas[] = {
    [QUOTIENT_NUM]     = {FORMULA_TEXT    , "1 + 2i", NULL, NULL},
    [QUOTIENT_DEN]     = {FORMULA_TEXT    , "1 − 2i", NULL, NULL},
    [QUOTIENT]         = {FORMULA_FRACTION, NULL, &formulas[QUOTIENT_NUM], &formulas[QUOTIENT_DEN]},
    [BRANCHES_NUM]     = {FORMULA_TEXT    , "√(9² + 40²) + ln(e³) + 3 + 2i", NULL, NULL},
    [BRANCHES_DEN]     = {FORMULA_TEXT    , "√(5² + 12²) − log₁₀(100)", NULL, NULL},
    [BRANCHES]         = {FORMULA_FRACTION, NULL, &formulas[BRANCHES_NUM], &formulas[BRANCHES_DEN]},
    [POWERS_NUM]       = {FORMULA_TEXT    , "(2 + 3i)³ + (1 − 2i)²", NULL, NULL},
    [POWERS_DEN]       = {FORMULA_TEXT    , "(2 − i)(1 + i)", NULL, NULL},
    [POWERS]           = {FORMULA_FRACTION, NULL, &formulas[POWERS_NUM], &formulas[POWERS_DEN]},
    [MIXED_NUM_DEG]    = {FORMULA_TEXT    , "(2 + 3i)³ + √(5² + 12²) × sin(30°)", NULL, NULL},
    [MIXED_NUM_RAD]    = {FORMULA_TEXT    , "(2 + 3i)³ + √(5² + 12²) × sin(π/6)", NULL, NULL},
    [MIXED_DEN]        = {FORMULA_TEXT    , "(1 − i)(2 + i)", NULL, NULL},
    [MIXED_DEG]        = {FORMULA_FRACTION, NULL, &formulas[MIXED_NUM_DEG], &formulas[MIXED_DEN]},
    [MIXED_RAD]        = {FORMULA_FRACTION, NULL, &formulas[MIXED_NUM_RAD], &formulas[MIXED_DEN]},
    [MIXED_LOG]        = {FORMULA_TEXT    , "+ ln(e³)", NULL, NULL},
    [MIXED_SUM_DEG]    = {FORMULA_ROW     , NULL, &formulas[MIXED_DEG], &formulas[MIXED_LOG]},
    [MIXED_SUM_RAD]    = {FORMULA_ROW     , NULL, &formulas[MIXED_RAD], &formulas[MIXED_LOG]},
    [FINAL_LOG]        = {FORMULA_MARKUP  , "+ ln(e<sup>√(9² + 40²)</sup>)", NULL, NULL},
    [FINAL_NUM]        = {FORMULA_ROW     , NULL, &formulas[POWERS], &formulas[FINAL_LOG]},
    [FINAL_ROOT]       = {FORMULA_TEXT    , "√(5² + 12²)", NULL, NULL},
    [FINAL_SIN_DEG]    = {FORMULA_TEXT    , "sin(30°)", NULL, NULL},
    [FINAL_SIN_RAD]    = {FORMULA_TEXT    , "sin(π/6)", NULL, NULL},
    [FINAL_RATIO_DEG]  = {FORMULA_FRACTION, NULL, &formulas[FINAL_ROOT], &formulas[FINAL_SIN_DEG]},
    [FINAL_RATIO_RAD]  = {FORMULA_FRACTION, NULL, &formulas[FINAL_ROOT], &formulas[FINAL_SIN_RAD]},
    [FINAL_LOG10]      = {FORMULA_TEXT    , "+ log₁₀(1000)", NULL, NULL},
    [FINAL_DEN_DEG]    = {FORMULA_ROW     , NULL, &formulas[FINAL_RATIO_DEG], &formulas[FINAL_LOG10]},
    [FINAL_DEN_RAD]    = {FORMULA_ROW     , NULL, &formulas[FINAL_RATIO_RAD], &formulas[FINAL_LOG10]},
    [FINAL_DEG]        = {FORMULA_FRACTION, NULL, &formulas[FINAL_NUM], &formulas[FINAL_DEN_DEG]},
    [FINAL_RAD]        = {FORMULA_FRACTION, NULL, &formulas[FINAL_NUM], &formulas[FINAL_DEN_RAD]},
};

static GtkWidget *formula_widget(const calc_formula_t *formula)
{
    if (formula->kind == FORMULA_TEXT || formula->kind == FORMULA_MARKUP) {
        GtkWidget *label = gtk_label_new(NULL);
        if (formula->kind == FORMULA_MARKUP)
            gtk_label_set_markup(GTK_LABEL(label), formula->text);
        else
            gtk_label_set_text(GTK_LABEL(label), formula->text);
        gtk_label_set_selectable(GTK_LABEL(label), true);
        gtk_widget_set_valign(label, GTK_ALIGN_CENTER);
        return label;
    }
    bool fraction = formula->kind == FORMULA_FRACTION;
    GtkWidget *box = gtk_box_new(fraction ? GTK_ORIENTATION_VERTICAL : GTK_ORIENTATION_HORIZONTAL, fraction ? 5 : 10);
    gtk_widget_set_valign(box, GTK_ALIGN_CENTER);
    GtkWidget *first = formula_widget(formula->first), *second = formula_widget(formula->second);
    if (fraction) {
        gtk_widget_add_css_class(box, "help-math-fraction");
        gtk_widget_set_margin_start(first, 6);
        gtk_widget_set_margin_end(first, 6);
    }
    gtk_box_append(GTK_BOX(box), first);
    if (fraction)
        gtk_box_append(GTK_BOX(box), gtk_separator_new(GTK_ORIENTATION_HORIZONTAL));
    gtk_box_append(GTK_BOX(box), second);
    return box;
}

static GtkWidget *formula_panel(const calc_formula_t *formula, const char *algebra)
{
    GtkWidget *panel = gtk_box_new(GTK_ORIENTATION_VERTICAL, 0);
    gtk_widget_add_css_class(panel, "help-algebra");
    gtk_accessible_update_property(GTK_ACCESSIBLE(panel), GTK_ACCESSIBLE_PROPERTY_LABEL, algebra, -1);
    GtkWidget *scroll = gtk_scrolled_window_new();
    gtk_scrolled_window_set_policy(GTK_SCROLLED_WINDOW(scroll), GTK_POLICY_AUTOMATIC, GTK_POLICY_NEVER);
    gtk_scrolled_window_set_overlay_scrolling(GTK_SCROLLED_WINDOW(scroll), false);
    gtk_scrolled_window_set_propagate_natural_height(GTK_SCROLLED_WINDOW(scroll), true);
    GtkWidget *equation = formula_widget(formula);
    gtk_widget_set_halign(equation, GTK_ALIGN_CENTER);
    gtk_scrolled_window_set_child(GTK_SCROLLED_WINDOW(scroll), equation);
    gtk_box_append(GTK_BOX(panel), scroll);
    return panel;
}

/* Share the same fraction layout between a worked lesson and the practice illustrations. */
GtkWidget *calc_help_algebra_new(const char *algebra, const char *numerator,
                                const char *denominator, const char *suffix)
{
    calc_formula_t top = {FORMULA_TEXT, numerator, NULL, NULL}, bottom = {FORMULA_TEXT, denominator, NULL, NULL};
    calc_formula_t main = numerator ? (calc_formula_t){FORMULA_FRACTION, NULL, &top, &bottom} :
                                     (calc_formula_t){FORMULA_TEXT, algebra, NULL, NULL};
    calc_formula_t tail = {FORMULA_TEXT, suffix, NULL, NULL}, row = {FORMULA_ROW, NULL, &main, &tail};
    return formula_panel(numerator && suffix && *suffix ? &row : &main, algebra);
}

/* Select an authored mathematical illustration without changing its question, answer or input sequences. */
GtkWidget *calc_help_practice_algebra_new(size_t index, bool degrees)
{
    static const unsigned choices[][2] = {
        [0] = {QUOTIENT,      QUOTIENT},
        [1] = {BRANCHES,      BRANCHES},
        [2] = {POWERS,        POWERS},
        [3] = {MIXED_SUM_RAD, MIXED_SUM_DEG},
        [4] = {FINAL_RAD,     FINAL_DEG},
    };
    if (index < 7 || index - 7 >= G_N_ELEMENTS(choices)) return NULL;
    const calc_practice_t *practice = calc_practice_at(index, degrees);
    return formula_panel(&formulas[choices[index - 7][degrees]], practice->algebra);
}
