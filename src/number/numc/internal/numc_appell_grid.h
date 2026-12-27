/**
 * @file numc_appell_grid.h
 * @brief Private caller-owned integer grids shared by native Appell work families.
 *
 * Only Numc recurrence implementations see these scratch views. Magnitudes use the shared integer
 * kernels without exposing concrete integer storage. Numerical owners and public callers continue
 * using number-t.h or the declaration-only controlled Appell interface.
 */
#pragma once
#if !defined(MARS_NUMC_APPELL_GRID_INTERNAL_ACCESS) && \
    (!defined(__INTELLISENSE__) || !defined(__INCLUDE_LEVEL__) || __INCLUDE_LEVEL__ > 0)
#error "Define MARS_NUMC_APPELL_GRID_INTERNAL_ACCESS immediately before including this private header"
#endif

#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>

#include "number-t.h"
#define MARS_NUMBER_INTEGER_INTERNAL_ACCESS
#include "number_integer.h"

/** @brief Borrowed original real component; its source owner must outlive capture. */
typedef struct _numr_t numr_t;

/** @brief Private finite owner; conversion never retains a borrowed input address. */
typedef struct _numf_t numf_t;

/** @brief Signed caller-owned scratch magnitude; no allocation or ownership is implicit in a view. */
typedef struct _numc_appell_grid_t {
    uint64_t *words; /**< Writable disjoint caller storage, valid for the enclosing work call. */
    size_t count; /**< Significant readable word count; zero denotes an unsigned zero. */
    bool negative; /**< Sign of a non-zero magnitude; normalisation clears a zero sign. */
} numc_appell_grid_t;

/**
 * @brief Borrow a normalised grid magnitude for a shared integer kernel.
 * @param value Required live view, unchanged and never retained.
 * @return Read-only borrowed integer view, valid only while value's word storage remains live.
 * No allocation, validation, ownership transfer or state change occurs; independent views are reentrant.
 */
static inline number_integer_view_t numc_appell_grid_view(const numc_appell_grid_t *value) {
    return (number_integer_view_t){.words = value->words, .count = value->count, .negative = value->negative};
}

/**
 * @brief Remove leading zero words and clear a zero sign in caller-owned scratch.
 * @param[in,out] value Required live writable view with readable count words.
 * @return No value. Words are neither allocated nor freed. Independent views are reentrant.
 */
void numc_appell_grid_normalise(numc_appell_grid_t *value);

/**
 * @brief Multiply a signed grid by a factor whose magnitude fits one native word.
 * @param source Borrowed normalised input, unchanged and never retained.
 * @param factor Signed copied factor, rejected when its magnitude exceeds UINT64_MAX.
 * @param capacity Writable result capacity in words; at least source->count+1 is required.
 * @param[out] result Fresh view with disjoint writable words; metadata is assigned during work.
 * @return True on completion, false for unsupported capacity/factor or kernel failure. Failed scratch
 * must be discarded; no input changes or owned allocations occur. Kernel errno is preserved.
 */
bool numc_appell_grid_product_word(const numc_appell_grid_t *source, __int128 factor, size_t capacity,
                                   numc_appell_grid_t *result);

/**
 * @brief Multiply a Cartesian grid by an exact Gaussian factor with word-sized coordinates.
 * @param value Borrowed two-coordinate grid, unchanged and never retained.
 * @param real_factor Signed real multiplier with magnitude at most UINT64_MAX.
 * @param imaginary_factor Signed imaginary multiplier with magnitude at most UINT64_MAX.
 * @param capacity Writable capacity of every output and scratch span, at least the longest input plus2.
 * @param[out] result Required fresh disjoint two-coordinate grid, assigned during work.
 * @param[in,out] scratch Required pair of disposable disjoint spans, also disjoint from value and result.
 * @return True on completion, false for unsupported factors/capacity or kernel failure. Failed scratch
 * and result must be discarded. No source, allocation ownership or host-mode changes occur; separate
 * caller-owned workspaces are reentrant and no address is retained.
 */
bool numc_appell_grid_gaussian_product(const numc_appell_grid_t value[2], __int128 real_factor,
                                       __int128 imaginary_factor, size_t capacity,
                                       numc_appell_grid_t result[2], numc_appell_grid_t scratch[2]);

/**
 * @brief Add or subtract signed grid magnitudes into disjoint scratch.
 * @param a Borrowed first normalised magnitude, unchanged.
 * @param b Borrowed second normalised magnitude, unchanged; may alias a.
 * @param subtract True for a-b, false for a+b.
 * @param capacity Writable result words, at least max(a->count,b->count)+1.
 * @param[out] result Fresh view with disjoint writable words; metadata is assigned during work.
 * @return True on completion, false for insufficient capacity or kernel failure. Failed scratch must
 * be discarded; no input or ownership changes occur and independently owned spans are reentrant.
 */
bool numc_appell_grid_sum(const numc_appell_grid_t *a, const numc_appell_grid_t *b, bool subtract,
                          size_t capacity, numc_appell_grid_t *result);

/**
 * @brief Multiply two signed grid magnitudes using the shared integer multiplication selection.
 * @param a Borrowed normalised first input, unchanged.
 * @param b Borrowed normalised second input, unchanged; may equal a for a square.
 * @param capacity Writable result words, at least a->count+b->count.
 * @param[out] result Fresh view with disjoint writable words; metadata is assigned during work.
 * @return True on completion, false for insufficient capacity or kernel scratch failure. Failed scratch
 * is unusable. Inputs and ordinary numerical ownership remain unchanged; disjoint calls are reentrant.
 */
bool numc_appell_grid_product(const numc_appell_grid_t *a, const numc_appell_grid_t *b, size_t capacity,
                              numc_appell_grid_t *result);

/**
 * @brief Truncate a finite value onto a caller-owned grid with fractional binary places.
 * @param value Borrowed complete finite value, unchanged and never retained.
 * @param fractional Exact non-negative grid scale; represented values use words*2^(-fractional).
 * @param capacity Writable result word capacity, validated before a left shift.
 * @param[out] result Fresh disjoint writable view, receiving magnitude and sign metadata.
 * @return True on completion, false on invalid finite input, unsupported capacity or integer failure.
 * Truncation is towards zero and is less than one grid unit. No source or ownership changes occur;
 * failed scratch must be discarded and independently owned views are reentrant.
 */
bool numc_appell_grid_capture(const numf_t *value, size_t fractional, size_t capacity, numc_appell_grid_t *result);

/**
 * @brief Capture bounded original dyadics with a common exact binary denominator.
 * @param sources Borrowed live real-component pointer array, with every selected entry non-NULL.
 * @param count Selected source count from one through14.
 * @param stride Source-pointer stride, one or two; caller proves the required array readable.
 * @param[out] integers Required count-slot array assigned signed numerators only after all captures qualify.
 * @param[out] bits Required common denominator exponent; no more than16.
 * @return One for exact unnamed dyadics, zero for unsupported sources or scale, minus one with
 * construction/allocation errno. Admission requires at most32 significant source bits and non-zero
 * source scales from-16 through8. Exact fractions require a power-of-two denominator; named values
 * decline. Temporary captures are released before return. No source/default/host-mode changes occur;
 * failure scratch is discarded and independently owned destinations are reentrant.
 */
int numc_appell_grid_dyadics(const numr_t *const *sources, unsigned count, unsigned stride,
                             __int128 *integers, unsigned *bits);
