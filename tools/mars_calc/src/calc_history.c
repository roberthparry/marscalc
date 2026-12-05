/**
 * @file calc_history.c
 * @brief Bounded calculator Undo/Redo transactions with atomic restoration from numerical replay sources.
 *
 * Snapshots own values and source positions. Successful new transactions clear Redo; failed operations and
 * mode switches preserve it. History traversal restores sources at the current precision without changing
 * entry or angle modes. Worker clones and saved sessions retain both directions and their numerical sources.
 */
#include <stdlib.h>
#include <string.h>

#include "computation-t.h"
#define MARS_CALC_INTERNAL_ACCESS
#include "calc_values_internal.h"
#define MARS_CALC_INTERNAL_ACCESS
#include "calc_history_internal.h"

static void history_clear(calc_values_t **snapshots, unsigned *count)
{
    while (*count) {
        calc_values_t *snapshot = snapshots[--*count];
        calc_values_clear(snapshot);
        free(snapshot);
        snapshots[*count] = NULL;
    }
}

static void history_push(calc_values_t **snapshots, unsigned *count, calc_values_t *snapshot)
{
    if (*count == CALC_UNDO_LIMIT) {
        calc_values_clear(snapshots[0]);
        free(snapshots[0]);
        memmove(snapshots, snapshots + 1, (CALC_UNDO_LIMIT - 1) * sizeof *snapshots);
        --*count;
    }
    snapshots[(*count)++] = snapshot;
}

static bool history_checkpoint(void)
{
    computation_t *control = computation_current();
    return !control || computation_checkpoint(control, 0);
}

/* Capture a prepared transaction only after all fallible snapshot work and cancellation checks succeed. */
bool calc_history_save(calc_t *calculator)
{
    calc_values_t *snapshot = calloc(1, sizeof *snapshot);
    bool copied = snapshot && calc_values_copy(snapshot, &calculator->values);
    bool ready = copied && history_checkpoint();
    if (!ready) {
        if (snapshot) calc_values_clear(snapshot);
        free(snapshot);
        calculator->error = copied ? "Calculation stopped" : "Cannot allocate an undo snapshot";
        return false;
    }
    history_push(calculator->undo, &calculator->undo_count, snapshot);
    history_clear(calculator->redo, &calculator->redo_count);
    calculator->error = "";
    return true;
}

/* Release both directions before clearing a calculation or destroying its controller. */
void calc_history_clear(calc_t *calculator)
{
    history_clear(calculator->undo, &calculator->undo_count);
    history_clear(calculator->redo, &calculator->redo_count);
}

static bool history_copy(calc_values_t **copy, unsigned *count, calc_values_t *const *source, unsigned length)
{
    for (unsigned i = 0; i < length; ++i) {
        copy[i] = calloc(1, sizeof *copy[i]);
        if (!copy[i]) return false;
        ++*count;
        if (!calc_values_copy(copy[i], source[i])) return false;
    }
    return true;
}

/* Keep worker transactions independent, including a Redo branch created earlier in this launch. */
bool calc_history_copy(calc_t *copy, const calc_t *source)
{
    return history_copy(copy->undo, &copy->undo_count, source->undo, source->undo_count) &&
           history_copy(copy->redo, &copy->redo_count, source->redo, source->redo_count);
}

/* Replay before publishing, then reuse the consumed snapshot to own the state needed in the other direction. */
bool calc_history_step(calc_t *calculator, bool redo)
{
    calc_values_t **from = redo ? calculator->redo : calculator->undo;
    calc_values_t **to = redo ? calculator->undo : calculator->redo;
    unsigned *from_count = redo ? &calculator->redo_count : &calculator->undo_count;
    unsigned *to_count = redo ? &calculator->undo_count : &calculator->redo_count;
    if (!*from_count) {
        calculator->error = redo ? "Nothing to redo" : "Nothing to undo";
        return false;
    }
    calc_values_t *snapshot = from[*from_count - 1], restored = {0};
    size_t start = calc_replay_count(calculator->replay);
    bool ok = calc_values_copy(&restored, snapshot) &&
              calc_values_refresh(&restored, calculator->replay, calc_guarded_precision(calculator->precision)) &&
              calc_values_select(&restored, calculator->mode) && history_checkpoint();
    if (!ok) {
        calc_values_clear(&restored);
        calc_replay_truncate(calculator->replay, start);
        calculator->error = redo ? "Cannot replay the undone calculator state" :
                                   "Cannot replay the preceding calculator state";
        return false;
    }
    from[--*from_count] = NULL;
    calc_values_clear(snapshot);
    *snapshot = calculator->values;
    calculator->values = restored;
    history_push(to, to_count, snapshot);
    calculator->error = "";
    return true;
}
