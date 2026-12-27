/**
 * @file number_native.h
 * @brief Declaration-only owning primitive kernels supplied by complete x86-64 functions.
 *
 * Only the primitive table implementation consumes these native entry points.
 * Their ABI writes a 24-byte owning result directly into the caller's return
 * destination. Portable builds use the private C methods instead. Numerical
 * callers use number-t.h and cannot select a concrete kernel.
 *
 * This interface is private to Number and its own verification clients. Other modules use
 * number-t.h or the controlled Number facades in src/internal/.
 *
 */
#pragma once

#if !defined(MARS_NUMBER_NATIVE_INTERNAL_ACCESS) && \
    (!defined(__INTELLISENSE__) || !defined(__INCLUDE_LEVEL__) || __INCLUDE_LEVEL__ > 0)
#error "Define MARS_NUMBER_NATIVE_INTERNAL_ACCESS immediately before including number_native.h"
#endif

#include "number-t.h"

/**
 * @brief Return the exact + result for two concrete u16 values.
 * @param left Borrowed live u16 handle, not modified or retained.
 * @param right Borrowed live u16 handle, not modified or retained.
 * @return Independent exact result, or invalid on promotion failure; release with num_destroy().
 * No allocation occurs unless the exact result requires arbitrary-width storage.
 */
number_t owned_add_u16(const number_t *left, const number_t *right);

/**
 * @brief Return the exact - result for two concrete u16 values.
 * @param left Borrowed live u16 handle, not modified or retained.
 * @param right Borrowed live u16 handle, not modified or retained.
 * @return Independent exact result, or invalid on promotion failure; release with num_destroy().
 * No allocation occurs unless the exact result requires arbitrary-width storage.
 */
number_t owned_sub_u16(const number_t *left, const number_t *right);

/**
 * @brief Return the exact * result for two concrete u16 values.
 * @param left Borrowed live u16 handle, not modified or retained.
 * @param right Borrowed live u16 handle, not modified or retained.
 * @return Independent exact result, or invalid on promotion failure; release with num_destroy().
 * No allocation occurs unless the exact result requires arbitrary-width storage.
 */
number_t owned_mul_u16(const number_t *left, const number_t *right);

/**
 * @brief Return the exact + result for two concrete i16 values.
 * @param left Borrowed live i16 handle, not modified or retained.
 * @param right Borrowed live i16 handle, not modified or retained.
 * @return Independent exact result, or invalid on promotion failure; release with num_destroy().
 * No allocation occurs unless the exact result requires arbitrary-width storage.
 */
number_t owned_add_i16(const number_t *left, const number_t *right);

/**
 * @brief Return the exact - result for two concrete i16 values.
 * @param left Borrowed live i16 handle, not modified or retained.
 * @param right Borrowed live i16 handle, not modified or retained.
 * @return Independent exact result, or invalid on promotion failure; release with num_destroy().
 * No allocation occurs unless the exact result requires arbitrary-width storage.
 */
number_t owned_sub_i16(const number_t *left, const number_t *right);

/**
 * @brief Return the exact * result for two concrete i16 values.
 * @param left Borrowed live i16 handle, not modified or retained.
 * @param right Borrowed live i16 handle, not modified or retained.
 * @return Independent exact result, or invalid on promotion failure; release with num_destroy().
 * No allocation occurs unless the exact result requires arbitrary-width storage.
 */
number_t owned_mul_i16(const number_t *left, const number_t *right);

/**
 * @brief Return the exact + result for two concrete u32 values.
 * @param left Borrowed live u32 handle, not modified or retained.
 * @param right Borrowed live u32 handle, not modified or retained.
 * @return Independent exact result, or invalid on promotion failure; release with num_destroy().
 * No allocation occurs unless the exact result requires arbitrary-width storage.
 */
number_t owned_add_u32(const number_t *left, const number_t *right);

/**
 * @brief Return the exact - result for two concrete u32 values.
 * @param left Borrowed live u32 handle, not modified or retained.
 * @param right Borrowed live u32 handle, not modified or retained.
 * @return Independent exact result, or invalid on promotion failure; release with num_destroy().
 * No allocation occurs unless the exact result requires arbitrary-width storage.
 */
number_t owned_sub_u32(const number_t *left, const number_t *right);

/**
 * @brief Return the exact * result for two concrete u32 values.
 * @param left Borrowed live u32 handle, not modified or retained.
 * @param right Borrowed live u32 handle, not modified or retained.
 * @return Independent exact result, or invalid on promotion failure; release with num_destroy().
 * No allocation occurs unless the exact result requires arbitrary-width storage.
 */
number_t owned_mul_u32(const number_t *left, const number_t *right);

/**
 * @brief Return the exact + result for two concrete i32 values.
 * @param left Borrowed live i32 handle, not modified or retained.
 * @param right Borrowed live i32 handle, not modified or retained.
 * @return Independent exact result, or invalid on promotion failure; release with num_destroy().
 * No allocation occurs unless the exact result requires arbitrary-width storage.
 */
number_t owned_add_i32(const number_t *left, const number_t *right);

/**
 * @brief Return the exact - result for two concrete i32 values.
 * @param left Borrowed live i32 handle, not modified or retained.
 * @param right Borrowed live i32 handle, not modified or retained.
 * @return Independent exact result, or invalid on promotion failure; release with num_destroy().
 * No allocation occurs unless the exact result requires arbitrary-width storage.
 */
number_t owned_sub_i32(const number_t *left, const number_t *right);

/**
 * @brief Return the exact * result for two concrete i32 values.
 * @param left Borrowed live i32 handle, not modified or retained.
 * @param right Borrowed live i32 handle, not modified or retained.
 * @return Independent exact result, or invalid on promotion failure; release with num_destroy().
 * No allocation occurs unless the exact result requires arbitrary-width storage.
 */
number_t owned_mul_i32(const number_t *left, const number_t *right);

/**
 * @brief Return the exact + result for two concrete u64 values.
 * @param left Borrowed live u64 handle, not modified or retained.
 * @param right Borrowed live u64 handle, not modified or retained.
 * @return Independent exact result, or invalid on promotion failure; release with num_destroy().
 * No allocation occurs unless the exact result requires arbitrary-width storage.
 */
number_t owned_add_u64(const number_t *left, const number_t *right);

/**
 * @brief Return the exact - result for two concrete u64 values.
 * @param left Borrowed live u64 handle, not modified or retained.
 * @param right Borrowed live u64 handle, not modified or retained.
 * @return Independent exact result, or invalid on promotion failure; release with num_destroy().
 * No allocation occurs unless the exact result requires arbitrary-width storage.
 */
number_t owned_sub_u64(const number_t *left, const number_t *right);

/**
 * @brief Return the exact * result for two concrete u64 values.
 * @param left Borrowed live u64 handle, not modified or retained.
 * @param right Borrowed live u64 handle, not modified or retained.
 * @return Independent exact result, or invalid on promotion failure; release with num_destroy().
 * No allocation occurs unless the exact result requires arbitrary-width storage.
 */
number_t owned_mul_u64(const number_t *left, const number_t *right);

/**
 * @brief Return the exact + result for two concrete i64 values.
 * @param left Borrowed live i64 handle, not modified or retained.
 * @param right Borrowed live i64 handle, not modified or retained.
 * @return Independent exact result, or invalid on promotion failure; release with num_destroy().
 * No allocation occurs unless the exact result requires arbitrary-width storage.
 */
number_t owned_add_i64(const number_t *left, const number_t *right);

/**
 * @brief Return the exact - result for two concrete i64 values.
 * @param left Borrowed live i64 handle, not modified or retained.
 * @param right Borrowed live i64 handle, not modified or retained.
 * @return Independent exact result, or invalid on promotion failure; release with num_destroy().
 * No allocation occurs unless the exact result requires arbitrary-width storage.
 */
number_t owned_sub_i64(const number_t *left, const number_t *right);

/**
 * @brief Return the exact * result for two concrete i64 values.
 * @param left Borrowed live i64 handle, not modified or retained.
 * @param right Borrowed live i64 handle, not modified or retained.
 * @return Independent exact result, or invalid on promotion failure; release with num_destroy().
 * No allocation occurs unless the exact result requires arbitrary-width storage.
 */
number_t owned_mul_i64(const number_t *left, const number_t *right);

/**
 * @brief Return the exact + result for two concrete u128 values.
 * @param left Borrowed live u128 handle, not modified or retained.
 * @param right Borrowed live u128 handle, not modified or retained.
 * @return Independent exact result, or invalid on promotion failure; release with num_destroy().
 * No allocation occurs unless the exact result requires arbitrary-width storage.
 */
number_t owned_add_u128(const number_t *left, const number_t *right);

/**
 * @brief Return the exact - result for two concrete u128 values.
 * @param left Borrowed live u128 handle, not modified or retained.
 * @param right Borrowed live u128 handle, not modified or retained.
 * @return Independent exact result, or invalid on promotion failure; release with num_destroy().
 * No allocation occurs unless the exact result requires arbitrary-width storage.
 */
number_t owned_sub_u128(const number_t *left, const number_t *right);

/**
 * @brief Multiply borrowed concrete unsigned 128-bit handles with direct promotion of proved wide products.
 * @param left Required live unsigned 128-bit handle, not changed or retained.
 * @param right Required live unsigned 128-bit handle, permitted to equal left; not changed or retained.
 * @return Owned exact result released with num_destroy(), or invalid on allocation failure.
 * Native code delegates narrower cases to its portable method; ordinary temporary scopes apply.
 */
number_t owned_mul_u128(const number_t *left, const number_t *right);

/**
 * @brief Apply checked portable multiplication of borrowed unsigned 128-bit handles.
 * @param left Required live unsigned 128-bit handle, not changed or retained.
 * @param right Required live unsigned 128-bit handle, permitted to equal left; not changed or retained.
 * @return Owned exact result released with num_destroy(), or invalid on promotion allocation failure.
 * Called by the native method for narrower magnitudes; ordinary ownership and scope rules apply.
 */
number_t owned_mul_u128_fallback(const number_t *left, const number_t *right);


/**
 * @brief Return the exact + result for two concrete i128 values.
 * @param left Borrowed live i128 handle, not modified or retained.
 * @param right Borrowed live i128 handle, not modified or retained.
 * @return Independent exact result, or invalid on promotion failure; release with num_destroy().
 * No allocation occurs unless the exact result requires arbitrary-width storage.
 */
number_t owned_add_i128(const number_t *left, const number_t *right);

/**
 * @brief Return the exact - result for two concrete i128 values.
 * @param left Borrowed live i128 handle, not modified or retained.
 * @param right Borrowed live i128 handle, not modified or retained.
 * @return Independent exact result, or invalid on promotion failure; release with num_destroy().
 * No allocation occurs unless the exact result requires arbitrary-width storage.
 */
number_t owned_sub_i128(const number_t *left, const number_t *right);
