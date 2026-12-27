/**
 * @file numf_storage.h
 * @brief Private finite-owner layout and owned rational multiples of pi.
 *
 * Only Numf's ownership and pi-provenance implementations inspect this representation. Ordinary
 * consumers use number_float.h and its immutable numerical views. The fixed prefix also
 * supplies the documented offsets of Numf's native rounding kernels; auxiliary pi caches never
 * change ordinary owners or their fast paths.
 */
#pragma once
#if !defined(MARS_NUMF_STORAGE_INTERNAL_ACCESS) && \
    (!defined(__INTELLISENSE__) || !defined(__INCLUDE_LEVEL__) || __INCLUDE_LEVEL__ > 0)
#error "Define MARS_NUMF_STORAGE_INTERNAL_ACCESS immediately before this header"
#endif

#define MARS_NUMBER_MATH_INTERNAL_ACCESS
#include "number_math.h"

/** @brief Private payload classification; finite classes precede the special-value boundary. */
typedef enum {
    NUMF_WORDS, /**< Canonical significand words. */
    NUMF_QFLOAT, /**< Cached binary64 component and canonical word. */
    NUMF_EXACT_DOUBLE, /**< Cached ordinary-range binary64 component and canonical word. */
    NUMF_NAMED, /**< Permanent catalogue descriptor or owned exact pi-factor recipe. */
    NUMF_SPECIAL_INFINITY, /**< Signed infinity. */
    NUMF_SPECIAL_NAN /**< Quiet NaN. */
} numf_storage_t;

/** @brief Allocation ownership, independent of the mathematical identity. */
typedef enum {
    NUMF_PERSISTENT, /**< Independently allocated owner. */
    NUMF_TEMPORARY, /**< Owner in the calling numerical workspace. */
    NUMF_EMBEDDED, /**< Payload borrowed from its enclosing allocation. */
    NUMF_IMMORTAL, /**< Permanent special descriptor. */
    NUMF_POOLED_PERSISTENT /**< Independent owner allocated through the bounded numerical allocator. */
} numf_lifetime_t;

/** @brief Private floating representation; never exposed by an installed header. */
struct _numf_t {
    size_t precision; /**< Significant-bit policy, or zero for a permanent named descriptor. */
    size_t count; /**< Canonical word count, or the owned pi recipe's payload-word count. */
    int64_t scale; /**< Binary scale; owned pi recipes instead hold their atomic cache-chain address. */
    bool negative; /**< Numerical sign, also the exact pi coefficient's sign. */
    unsigned char storage; /**< A numf_storage_t classification. */
    unsigned char short_bits; /**< Short significand width, or a pi recipe's cached twelfth-turn index plus one. */
    unsigned char constant_id; /**< Catalogue identity plus one, or NUMF_PI_RECIPE for an owned pi factor. */
    unsigned char lifetime; /**< A numf_lifetime_t allocation policy. */
    uint64_t digits[]; /**< Significand/cache words, or pi recipe lengths, point address and exact coefficient words. */
};

/** @brief Private identity reserved for an independently owned rational multiple of pi. */
enum { NUMF_PI_RECIPE = NUMF_CONST_COUNT + 1 };

/**
 * @brief Materialise an owned exact pi factor at a requested precision.
 * @param value Borrowed validated NUMF_PI_RECIPE owner, unchanged except for immutable cache publication.
 * @param precision Required significant bits; the owner's own budget receives its exact rounded snapshot.
 * @return Borrowed ordinary point valid until value is released, or NULL with ENOMEM/EOVERFLOW/ERANGE.
 * Wider requests may retain additional guard bits. Concurrent immutable borrowers are supported;
 * destruction requires that all borrowers have finished. No default or host-mode changes occur.
 */
const numf_t *numf_pi_borrow(const numf_t *value, size_t precision);

/**
 * @brief Copy an owned pi recipe without sharing its numerical cache or coefficient storage.
 * @param value Borrowed validated pi recipe, unchanged and never retained.
 * @param precision Requested significant-bit policy.
 * @return Independent persistent numf_free() owner, or NULL with EINVAL/ENOMEM/EOVERFLOW.
 * Numerical caches are initially empty; independent immutable uses are reentrant.
 */
numf_t *numf_pi_clone(const numf_t *value, size_t precision);

/**
 * @brief Release all numerical cache generations belonging to one pi recipe.
 * @param value Owned validated recipe, whose cache pointers are cleared before release.
 * No coefficient bytes or enclosing allocation are freed. Call only after its borrowers finish;
 * repeated calls are harmless and no shared catalogue generation is affected.
 */
void numf_pi_clear(numf_t *value);

/**
 * @brief Derive exact arithmetic between two pi-related sources where the result remains rational or linear in pi.
 * @param left Borrowed live floating source, unchanged and never retained.
 * @param right Borrowed live floating source, unchanged and never retained.
 * @param operation Valid concrete arithmetic operation.
 * @param[out] factor Required fresh exact coefficient owner on success, released with num_destroy().
 * @param[out] angular Required output, true for a multiple of pi and false for a cancelled pi quotient.
 * @return One on recognition, zero with outputs unchanged otherwise, or minus one with a native error.
 * Only provenance proves an identity; rounded proximity does not. Calls do not alter defaults or host mode.
 */
int numf_pi_binary_factor(const numf_t *left, const numf_t *right, numf_operation_t operation,
                         number_t *factor, bool *angular);

/**
 * @brief Preserve exact pi factors and recognised signed catalogue pairs during binary scaling.
 * @param value Borrowed live named source, unchanged and never retained.
 * @param shift Checked signed power-of-two scale change.
 * @param negate Whether to reverse the numerical sign.
 * @param precision Required significant-bit policy.
 * @param[out] result Fresh required slot assigned an independent numf_free() owner on recognition.
 * @return One on recognition, zero with output unchanged otherwise, or minus one with a native error.
 * Exact coefficients are retained without decimal conversion; defaults and host mode are unchanged.
 */
int numf_pi_scaled(const numf_t *value, int64_t shift, bool negate, size_t precision, numf_t **result);
