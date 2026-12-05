/**
 * @file calc_replay_data_internal.h
 * @brief Owned instruction/page representation shared by replay execution and its native session codec.
 *
 * Calculator consumers use calc_replay_internal.h. Pages become immutable when shared by worker snapshots;
 * only a uniquely owned final page can be appended. Earlier result positions give direct operand access.
 */
#if !defined(MARS_CALC_INTERNAL_ACCESS) && \
    (!defined(__INTELLISENSE__) || !defined(__INCLUDE_LEVEL__) || __INCLUDE_LEVEL__ > 0)
#error "Define MARS_CALC_INTERNAL_ACCESS immediately before including calc_replay_data_internal.h"
#endif
#ifndef MARS_CALC_REPLAY_DATA_INTERNAL_H
#define MARS_CALC_REPLAY_DATA_INTERNAL_H

#include <stdatomic.h>

#define MARS_SHARED_CALC_INTERNAL_ACCESS
#include "calc_replay_internal.h"
#define MARS_CALC_INTERNAL_ACCESS
#include "calc_internal.h"

/** @brief Stable session instruction tags; calls always have at least one earlier operand. */
typedef enum { CALC_REPLAY_LITERAL, CALC_REPLAY_CONSTANT, CALC_REPLAY_FROZEN, CALC_REPLAY_CALL } calc_replay_kind_t;

/** @brief Forward instruction with owned source data and directly indexed operand positions. */
typedef struct {
    string_t *text; /**< Owned literal, constant name, frozen numeric record or canonical operation name. */
    size_t *arguments; /**< Owned arity-element earlier positions, or NULL for a source. */
    const calc_operation_t *operation; /**< Borrowed validated descriptor for a call, otherwise NULL. */
    size_t start; /**< Earliest required one-based instruction position. */
    unsigned count; /**< Number of arguments, bounded by CALC_STACK_LIMIT. */
    calc_angle_mode_t angles; /**< Captured circular-angle convention. */
    calc_replay_kind_t kind; /**< Stable source/call discriminator. */
} calc_replay_instruction_t;

/** @brief Small copy-on-write page capacity and maximum list page count. */
enum { CALC_REPLAY_PAGE = 64, CALC_REPLAY_PAGES = CALC_REPLAY_LIMIT / CALC_REPLAY_PAGE };

/** @brief Reference-counted page, mutable only when uniquely owned. */
typedef struct {
    atomic_uint references; /**< Owners across independent calculator worker snapshots. */
    size_t count; /**< Initialised owned instructions in this page. */
    calc_replay_instruction_t instructions[CALC_REPLAY_PAGE]; /**< Ordered owned instructions. */
} calc_replay_page_t;

/** @brief Owning list cursor with shared immutable prefix pages. */
struct _calc_replay_t {
    calc_replay_page_t *pages[CALC_REPLAY_PAGES]; /**< Owning page references, NULL beyond the logical end. */
    size_t count; /**< Current finish position, excluding uncommitted truncated suffixes. */
    size_t bytes; /**< Bounded logical instruction/payload byte count. */
};

/**
 * @brief Borrow an instruction by its one-based result position.
 * @param replay Borrowed list. @param position One-based position.
 * @return Borrowed instruction until the list is mutated, or NULL outside the range; never free it.
 */
const calc_replay_instruction_t *calc_replay_at(const calc_replay_t *replay, size_t position);

/**
 * @brief Append a validated owned instruction, computing its start marker.
 * @param replay Borrowed mutable list. @param instruction Required owning instruction, cleared on success only.
 * @return New result position, or zero on invalid operands, allocation failure or a resource limit.
 */
size_t calc_replay_append(calc_replay_t *replay, calc_replay_instruction_t *instruction);

/** @brief Release an owned instruction and reset it. @param instruction Required initialised instruction. */
void calc_replay_instruction_clear(calc_replay_instruction_t *instruction);

#endif
