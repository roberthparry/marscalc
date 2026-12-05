/**
 * @file calc_main.c
 * @brief Desktop calculator entry point and display-independent numeric evaluation command.
 *
 * Ordinary invocation opens the native GTK window and restores preferences and the last saved calculation. --evaluate uses
 * the same controller without opening
 * a display, and --smoke-test exercises native widgets before saving a disposable verification image.
 */
#include <string.h>

#include "format-t.h"
#include "calc_engine.h"
#define MARS_SHARED_CALC_INTERNAL_ACCESS
#include "calc_application_internal.h"

/* Select desktop use or headless numeric evaluation; only the desktop owns preference persistence. */
int main(int argc, char **argv)
{
    if (argc == 3 && !strcmp(argv[1], "--evaluate")) {
        calc_t *calculator = calc_new();
        bool ok = calculator && calc_enter(calculator, argv[2]);
        string_t *result = ok ? calc_result_text(calculator) : NULL;
        if (result)
            ok = fmt_print("{result}\n", FMT(result)) >= 0;
        else
            fmt_print("Calculator: {error}\n", FMT(error, calc_error(calculator)));
        string_free(result);
        calc_free(calculator);
        return !ok;
    }
    if (argc == 3 && !strcmp(argv[1], "--smoke-test"))
        return calc_gui_run(1, argv, argv[2]);
    return calc_gui_run(argc, argv, NULL);
}
