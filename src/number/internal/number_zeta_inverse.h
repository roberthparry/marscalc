/**
 * @file number_zeta_inverse.h
 * @brief Controlled native contour counting for height-ordered zeta preimages.
 *
 * The Number implementation and the independent local Number implementation share these portable
 * probes without importing a numerical backend. Copied Cartesian observations and rectangles expose
 * no controller or concrete numerical layouts. Final significant digits belong to the caller's
 * precision-aware real/complex backend; ordinary callers use number-t.h.
 *
 * This interface is private to Number and its own verification clients. Other modules use
 * number-t.h or the controlled Number facades in src/internal/.
 *
 */
#pragma once
#if !defined(MARS_SHARED_NUMBER_ZETA_INVERSE_INTERNAL_ACCESS) && \
    (!defined(__INTELLISENSE__) || !defined(__INCLUDE_LEVEL__) || __INCLUDE_LEVEL__ > 0)
#error "Define MARS_SHARED_NUMBER_ZETA_INVERSE_INTERNAL_ACCESS immediately before this header"
#endif

#include <stdbool.h>
#include <stddef.h>

/**
 * @brief Poll a caller-owned cooperative computation controller during root counting.
 * @param context Borrowed caller state, valid for the enclosing call and never retained.
 * @return True to continue, false to cancel with ECANCELED. No ownership is transferred; callback
 * synchronisation and any state mutation belong to the caller.
 */
typedef bool (*number_zeta_checkpoint_t)(void *context);

/**
 * @brief Bound the entire function (s-1)(zeta(s)-target) over one complex input disk.
 * @param point Borrowed two-element real/imaginary disk centre, retained only during this call.
 * @param radius Non-negative input disk radius; large disks may return an infinite enclosure.
 * @param target Borrowed Cartesian target centre, with the same lifetime.
 * @param target_radius Non-negative target capture radius.
 * @param[out] result Required two-element destination assigned the computed function centre on success.
 * @param[out] error Required destination assigned a non-negative absolute complex-radius estimate.
 * @param[out] slope Optional two-element destination for a derivative trial; this is not a derivative certificate.
 * @return True for an enclosure, including infinity when subdivision is required; false with EINVAL,
 * ENOMEM or EOVERFLOW. Native elementary-function allowances are experimental and independently
 * checked; this interface does not claim universal libm certification. Defaults and host modes are unchanged.
 */
bool number_zeta_probe(const long double point[2], long double radius, const long double target[2],
                      long double target_radius, long double result[2], long double *error,
                      long double slope[2]);

/** @brief Independently copied rectangle isolating one non-real zeta preimage. */
typedef struct _number_zeta_box_t {
    long double left; /**< Non-negative boundary of the positive-real-part search, never a root coordinate claim. */
    long double right; /**< Right boundary certified by the enumeration caller's tail exclusion. */
    long double bottom; /**< Lower imaginary boundary. */
    long double top; /**< Upper imaginary boundary. */
} number_zeta_box_t;

/**
 * @brief Locate the indexed upper-half-plane root by contour counting and subdivision.
 * @param target Borrowed real/imaginary target centre, unchanged and never retained.
 * @param target_radius Non-negative capture uncertainty shared by both target components.
 * @param right Initial right-half-plane exclusion boundary greater than one; the native tail check
 * increases it when necessary to exclude roots beyond the captured target's boundary.
 * @param real_target True only when the original target is mathematically real.
 * @param index Positive ordinal, counted by increasing imaginary part rather than zero continuation.
 * @param checkpoint Optional cooperative cancellation callback, called during contour work.
 * @param checkpoint_context Borrowed callback context, never retained after return.
 * @param[out] result Required destination assigned an independently copied one-root box on success.
 * @return True on success, false with EINVAL/ENOMEM/EOVERFLOW/ERANGE or the checkpoint's stop error. Finite probe depth, height,
 * contour work and unresolved boundary/ordering limits report ERANGE without guessing an ordinal.
 * The pole is removed analytically; real-axis roots are excluded. Defaults and host modes are unchanged.
 */
bool number_zeta_indexed_box(const long double target[2], long double target_radius, long double right,
                            bool real_target, unsigned index, number_zeta_checkpoint_t checkpoint,
                            void *checkpoint_context, number_zeta_box_t *result);
