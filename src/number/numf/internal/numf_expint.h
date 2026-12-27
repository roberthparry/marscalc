/**
 * @file numf_expint.h
 * @brief Private native real exponential-integral algorithm declarations.
 *
 * Only Numf's owning family and its real series implementations consume these declarations.
 * Other modules use the declaration-only number_numeric.h facade; public numerical
 * callers use number-t.h. Returned work is provisional until an enclosing rounding check.
 */
#pragma once
#if !defined(MARS_NUMF_EXPINT_INTERNAL_ACCESS) && \
    (!defined(__INTELLISENSE__) || !defined(__INCLUDE_LEVEL__) || __INCLUDE_LEVEL__ > 0)
#error "Define MARS_NUMF_EXPINT_INTERNAL_ACCESS immediately before this header"
#endif

#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>

/** @brief Opaque native finite owner; returned work is released with numf_free(). */
typedef struct _numf_t numf_t;

/** @brief Opaque original real-only owner; borrowed sources remain unchanged and are never retained. */
typedef struct _numr_t numr_t;

/** @brief Borrowed canonical finite view; its owning value controls the word lifetime. */
typedef struct _numf_view_t numf_view_t;

/**
 * @brief Reduce a selected finite magnitude to the signed126-bit residual (abs(source)-A)/A.
 * @param source Borrowed canonical finite view, unchanged, within the selected anchor's neighbourhood.
 * @param anchor_word Positive dyadic anchor numerator from16 through31.
 * @param anchor_scale Binary exponent multiplying anchor_word, supplied by grid selection.
 * @param[out] argument Receives floor(abs((abs(source)-A)/A)*2^126), required fresh storage.
 * @param[out] negative Receives whether the residual is negative; source sign is ignored.
 * @return true on successful bounded reduction, false with EOVERFLOW or a selected integer-kernel
 * error on failure. No owners or retained addresses are created; independent calls are reentrant.
 */
bool numf_expint_grid_argument(const numf_view_t *source, uint64_t anchor_word, int64_t anchor_scale,
                                unsigned __int128 *argument, bool *negative);

/**
 * @brief Select the nearest dyadic grid anchor for a finite magnitude in[1/16,1024].
 * @param source Borrowed finite owner matching view, unchanged and never retained.
 * @param view Borrowed canonical view of source, unchanged; its sign is ignored.
 * @param[out] row Receives the direct row index below225 only on success.
 * @param[out] word Receives the anchor numerator from16 through31 only on success.
 * @param[out] scale Receives the anchor's binary exponent only on success.
 * @return One for selection, zero outside the finite grid, minus one for a kernel failure.
 * Sources are never changed; no allocation, host floating arithmetic or numerical owners occur.
 * Required pointers must be non-NULL. Disjoint output slots and immutable inputs permit reentrant calls.
 */
int numf_expint_grid_select(const numf_t *source, const numf_view_t *view, unsigned *row,
                            uint64_t *word, int64_t *scale);


/**
 * @brief Try bounded short E1 interpolation before the shared original-source refinement.
 * @param source Borrowed positive real-only original, never modified or retained.
 * @param precision Valid final significant budget; budgets above106 bits are declined.
 * @param[out] result Required fresh slot assigned an independent numf_free() owner on acceptance.
 * @return One after identical enclosing-endpoint rounding, zero outside the admitted region or
 * for an ambiguous interval, minus one with EINVAL/ENOMEM/EOVERFLOW/ERANGE. Native generated
 * moments, bounded exponential reduction and exact integer products supply every digit. The
 * caller captures or escapes workspace results before its region expires; defaults and host mode
 * are unchanged. Independent immutable calls with separately owned results are reentrant.
 */
int numf_expint_e1_short(const numr_t *source, size_t precision, numf_t **result);

/**
 * @brief Compute real Ei through a signed fixed-point factorial series.
 * @param source Borrowed non-zero finite input captured at working+32 bits, unchanged and never retained.
 * @param working Guarded significant work budget from32 through65504.
 * @param[out] result Required fresh slot assigned an independent numf_free() owner on success.
 * @param[out] error Required absolute binary error-radius exponent destination.
 * @return One on success, zero for an unsupported argument, minus one with EINVAL/ENOMEM/EOVERFLOW/ERANGE.
 * Native Euler and logarithm work complete the principal real value; final rounding belongs to the
 * enclosing family. Scratch stays local, defaults and host mode are unchanged, and immutable calls are reentrant.
 */
int numf_expint_series_work(const numf_t *source, size_t working, numf_t **result, __int128 *error);

/**
 * @brief Compute real Ei using a bounded principal-value or alternating asymptotic expansion.
 * @param source Borrowed finite source captured at working+32 bits, unchanged and never retained.
 * @param working Guarded significant work budget from32 through65504.
 * @param[out] result Required fresh slot assigned an independent numf_free() work owner on success.
 * @param[out] error Required absolute binary radius exponent destination, assigned only on success.
 * @return One for enclosed work, zero outside algorithm selection, minus one with
 * EINVAL/ENOMEM/EOVERFLOW/ERANGE. No final rounding, source/default/host-mode mutation or scratch escape
 * occurs. Ordinary temporary workspaces apply; independently owned results permit concurrent calls.
 */
int numf_expint_asympt_work(const numf_t *source, size_t working, numf_t **result, __int128 *error);

/**
 * @brief Sum wide real Ei at either captured unit argument through balanced exact integer products.
 * @param source Borrowed finite source captured at working+32 bits, unchanged and never retained.
 * @param working Guarded significant work budget from32 through65504.
 * @param[out] result Required fresh slot assigned an independent numf_free() work owner on success.
 * @param[out] error Required absolute binary radius exponent destination, assigned only on success.
 * @return One for enclosed unit work, zero outside selection, minus one with
 * EINVAL/ENOMEM/EOVERFLOW/ERANGE. Input-capture uncertainty and an omitted factorial tail are included;
 * temporary integers are released before return. No default or host-mode changes occur.
 */
int numf_expint_unit_work(const numf_t *source, size_t working, numf_t **result, __int128 *error);
