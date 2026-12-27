/**
 * @file number_display.h
 * @brief Controlled per-handle presentation metadata for the numerical facade and real components.
 *
 * Presentation variants retain the existing concrete dispatch layout and numerical ownership. Only
 * facade implementations and ordinary policy tests may attach overrides. Public callers use the two
 * observation queries in number-t.h; no storage or allocation controls are exposed by this interface.
 *
 * This interface is private to Number and its own verification clients. Other modules use
 * number-t.h or the controlled Number facades in src/internal/.
 *
 */
#pragma once
#if !defined(MARS_NUMBER_DISPLAY_INTERNAL_ACCESS) && \
    (!defined(__INTELLISENSE__) || !defined(__INCLUDE_LEVEL__) || __INCLUDE_LEVEL__ > 0)
#error "Define MARS_NUMBER_DISPLAY_INTERNAL_ACCESS immediately before this header"
#endif

#include <stdatomic.h>

#include "number-t.h"

/**
 * @brief Attach an explicit presentation policy to the returned handle alone.
 * @param value Owning or borrowed alias; its numerical storage and lifetime are unchanged.
 * @param display Exact or floating; other categories leave the handle unchanged.
 * @return The same ownership with a private immutable policy row, or the original invalid handle.
 * No allocation or numerical conversion occurs; do not destroy both the original alias and returned
 * handle. Immutable payloads are untouched. Independent calls are reentrant and preserve errno.
 */
number_t number_with_display(number_t value, num_display_t display);

/** @brief Opaque concrete dispatch row; storage belongs to the numerical value layer. */
typedef struct _number_backend_t number_backend_t;

/**
 * @brief Once-published scalar integer-presentation row for native floating result wrappers.
 * Initially NULL; the presentation module publishes the permanent read-only row with release ordering
 * only after every variant is initialised. Native consumers acquire-load it and use
 * num_integral_backend(false) when NULL. It is never assigned, destroyed or modified by consumers.
 * The cache contains no numerical data or ownership and leaves precision, errno and host modes alone.
 */
extern _Atomic(const number_backend_t *) num_integral_float_backend;

/**
 * @brief Borrow the immutable integer-presentation row for a newly created floating owner.
 * @param cartesian True selects a complex owner containing two ordinary floating coordinates; false
 * selects a scalar float owner. Callers have already proved the representation and desired presentation.
 * @return Permanent read-only dispatch row. It is never destroyed or modified by the caller; only a
 * fresh correctly typed numerical handle may use it. No allocation, ownership transfer, numerical work,
 * precision/default/errno change occurs. One-time initialisation is synchronised, and reads are reentrant.
 */
const number_backend_t *num_integral_backend(bool cartesian);

/**
 * @brief Read only an explicit per-handle presentation override.
 * @param value Borrowed live or invalid handle, unchanged and never retained.
 * @return Exact or floating for an override, otherwise inherit. No allocation or failure occurs;
 * errno and global defaults are preserved and independent calls are reentrant.
 */
num_display_t num_display_override(number_t value);

/**
 * @brief Clone a policy-bearing value through its original numerical owner.
 * @param value Borrowed valid policy-bearing handle; never consumed or modified.
 * @return Independent num_destroy() owner retaining the policy, or invalid with the original
 * allocation error. This callback also identifies private policy rows without changing their ABI.
 * Scope registration remains with the original owner; independent calls are reentrant.
 */
number_t num_display_clone(number_t value);

/**
 * @brief Apply scalar arithmetic policy after performing an operation on canonical numerical handles.
 * @param left Borrowed live operand, unchanged and never retained.
 * @param right Borrowed live operand, unchanged and never retained.
 * @param operation Add, subtract, multiply or divide, numbered zero through three.
 * @return Independent num_destroy() result, or invalid with the numerical operation's error.
 * Floating scalar presentation propagates independently of exact storage. Non-real complex operands
 * retain their component arithmetic policies. Defaults and host rounding are unchanged; reentrant.
 */
number_t num_display_binary(const number_t *left, const number_t *right, unsigned operation);
