/**
 * @file calc_internal.h
 * @brief Private operation dispatch and numeric parser boundary for the calculator controller.
 *
 * Only calculator implementation files consume this interface. Application callers use calc_engine.h.
 * Operations return owned number_t handles; parsing borrows both input and the previous result.
 */
#if !defined(MARS_CALC_INTERNAL_ACCESS) && \
    (!defined(__INTELLISENSE__) || !defined(__INCLUDE_LEVEL__) || __INCLUDE_LEVEL__ > 0)
#error "Define MARS_CALC_INTERNAL_ACCESS immediately before including calc_internal.h"
#endif
#ifndef MARS_CALC_INTERNAL_H
#define MARS_CALC_INTERNAL_H

#include "calc_engine.h"
#include "calc_functions.h"
#define MARS_SHARED_CALC_INTERNAL_ACCESS
#include "calc_core_internal.h"

/**
 * @brief Add the calculator's guard bits to a validated display precision.
 * @param bits Selected precision from 53 to 262144 bits.
 * @return Internal working precision, or zero for an invalid selection; no numeric context is changed.
 */
unsigned calc_guarded_precision(unsigned bits);

/**
 * @brief Copy a numeric value without applying the current rational-size budget.
 * @param value Borrowed number. @return Owned lossless copy released with num_destroy(), or NUM_NAN on failure.
 */
number_t calc_value_clone(number_t value);

/** @brief Angular treatment recorded once in the generated catalogue. */
typedef enum {
    CALC_ANGLE_NONE, /**< Dimensionless or otherwise unaffected by the angular convention. */
    CALC_ANGLE_INPUT_0, /**< The first argument is a circular angle. */
    CALC_ANGLE_INPUT_1, /**< The second argument is a circular angle, as in general Clausen. */
    CALC_ANGLE_OUTPUT, /**< The native result is a radian angle. */
    CALC_ANGLE_DMS, /**< The native result is decimal degrees constructed from DMS input. */
    CALC_ANGLE_SIN, /**< First-argument circular sin; native identities handle degree quadrants after conversion. */
    CALC_ANGLE_COS, /**< First-argument circular cos; native identities handle degree quadrants after conversion. */
    CALC_ANGLE_TAN, /**< First-argument circular tan; native identities handle degree quadrants after conversion. */
    CALC_ANGLE_SEC, /**< First-argument circular sec; native identities handle degree quadrants after conversion. */
    CALC_ANGLE_COSEC, /**< First-argument circular cosec; native identities handle degree quadrants after conversion. */
    CALC_ANGLE_COT, /**< First-argument circular cot; native identities handle degree quadrants after conversion. */
    CALC_ANGLE_VERSIN, /**< First-argument circular versin; native identities handle degree quadrants after conversion. */
    CALC_ANGLE_VERCOS, /**< First-argument circular vercos; native identities handle degree quadrants after conversion. */
    CALC_ANGLE_COVERSIN, /**< First-argument circular coversin; native identities handle degree quadrants after conversion. */
    CALC_ANGLE_COVERCOS, /**< First-argument circular covercos; native identities handle degree quadrants after conversion. */
    CALC_ANGLE_HAVERSIN, /**< First-argument circular haversin; native identities handle degree quadrants after conversion. */
    CALC_ANGLE_HAVERCOS, /**< First-argument circular havercos; native identities handle degree quadrants after conversion. */
    CALC_ANGLE_HACOVERSIN, /**< First-argument circular hacoversin; native identities handle degree quadrants after conversion. */
    CALC_ANGLE_HACOVERCOS /**< First-argument circular hacovercos; native identities handle degree quadrants after conversion. */
} calc_angle_role_t;

/** @brief Typed numerical operation; the compact perfect-hash table is private to generated calc_catalog.c. */
struct _calc_operation_t {
    calc_function_t info; /**< Immutable public discovery metadata. */
    unsigned dispatch; /**< Typed callback selector, 0–7 for fixed arity or 8 for variable arity. */
    calc_angle_role_t angle; /**< Input or output conversion policy; native mathematics always uses radians. */
    union {
        number_t (*f0)(void); /**< Zero-argument constructor. */
        number_t (*f1)(number_t); /**< One-argument function. */
        number_t (*f2)(number_t, number_t); /**< Two-argument function. */
        number_t (*f3)(number_t, number_t, number_t); /**< Three-argument function. */
        number_t (*f4)(number_t, number_t, number_t, number_t); /**< Four-argument function. */
        number_t (*f5)(number_t, number_t, number_t, number_t, number_t); /**< Five-argument function. */
        number_t (*f6)(number_t, number_t, number_t, number_t, number_t, number_t); /**< Six-argument function. */
        number_t (*f7)(number_t, number_t, number_t, number_t, number_t, number_t, number_t); /**< Seven arguments. */
        number_t (*fv)(const number_t *, unsigned); /**< Bounded variable-argument function. */
    } call; /**< Active callback selected by dispatch; numerical inputs are borrowed. */
};

/**
 * @brief Borrow a generated operation by alphabetical catalogue position.
 * @param index Zero-based position.
 * @return Process-lifetime operation, or NULL outside the catalogue; no allocation occurs.
 */
const calc_operation_t *calc_operation_at(size_t index);

/**
 * @brief Evaluate an entry while recording a forward replay list shared by both entry modes.
 * @param input Borrowed original entry. @param previous Borrowed answer used by ans.
 * @param error Required destination for a static diagnostic. @param angles Captured angular convention.
 * @param replay Mutable list, or NULL to evaluate without recording. @param previous_position Answer result position.
 * @param position Optional output for the new result position, zero on failure or without recording.
 * @return Owned number released with num_destroy(), or NUM_NAN on failure; failed parsing rolls back its instructions.
 */
number_t calc_parse_record(const char *input, number_t previous, const char **error, calc_angle_mode_t angles,
                           calc_replay_t *replay, size_t previous_position, size_t *position);

/**
 * @brief Borrow the stored answer for module-owned formatting without cloning its payload.
 * @param calculator Borrowed state, accessed exclusively during the call and subsequent formatting.
 * @return Shallow borrowed value valid until the next mutation; NUM_NAN without an answer. Never destroy this handle.
 */
number_t calc_borrow_result(const calc_t *calculator);

#endif
