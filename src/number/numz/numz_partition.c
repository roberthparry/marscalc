/**
 * @file numz_partition.c
 * @brief Exact partition counts using a packed pentagonal recurrence and one final numerical owner.
 *
 * All intermediate non-negative magnitudes occupy one zero-initialised allocation.
 * Euler's alternating pairs permit unsigned accumulation: each negative pair is
 * bounded by the preceding positive pair, since partition counts are increasing.
 * Word operations avoid constructing numerical handles for recurrence terms.
 * The result owns an independent copy; no intermediate storage survives the call.
 */
#include <errno.h>
#include <limits.h>
#include <stdlib.h>

#include "number-t.h"
#define MARS_NUMBER_CONTROL_INTERNAL_ACCESS
#include "number_control.h"
#define MARS_NUMBER_PRIMITIVE_INTERNAL_ACCESS
#include "number_primitive.h"
#define MARS_NUMBER_INTEGER_INTERNAL_ACCESS
#include "number_integer.h"
#define MARS_NUMZ_WORDS_INTERNAL_ACCESS
#include "numz_words.h"
#define MARS_NUMZ_ROOT_INTERNAL_ACCESS
#include "numz_root.h"
#define MARS_NUMZ_SEQUENCES_INTERNAL_ACCESS
#include "numz_sequences.h"

/* For s=ceil(sqrt(n)), log(p(n)) < n/s+2s <= 3s < 5s*log(2).
 * The generating-product bound follows from exp(u)-1 >= u and sum(1/k^2)<2.
 * An additional bit-length(n)+1 bounds every partial sum by (n+1)*p(n). */
static size_t partition_stride(unsigned long n)
{
    uint64_t root = numz_isqrt_pair(n, 0);
    root += root * root != n;
    size_t count_bits = n ? sizeof(unsigned long) * CHAR_BIT - (unsigned)__builtin_clzl(n) : 0;
    if (root > (SIZE_MAX - count_bits - 64) / 5)
        return SIZE_MAX;
    return (5 * (size_t)root + count_bits + 64) / 64;
}

/* Generate successive pentagonal offsets without a quadratic index expression. */
static bool partition_row(uint64_t *output, const uint64_t *values, size_t stride, size_t index)
{
    size_t first = 1, k = 1;
    while (first <= index) {
        if (!number_work_step("Partition recurrence"))
            return false;
        const uint64_t *term = values + (index - first) * stride;
        if (k & 1)
            (void)numz_words_add(output, output, term, stride);
        else
            (void)numz_words_sub_inplace(output, term, stride);
        if (k <= index - first) {
            term = values + (index - first - k) * stride;
            if (k & 1)
                (void)numz_words_add(output, output, term, stride);
            else
                (void)numz_words_sub_inplace(output, term, stride);
        }
        if (k > (index - first) / 3)
            break;
        size_t increment = 3 * k + 1;
        if (increment > index - first)
            break;
        first += increment;
        ++k;
    }
    return true;
}

/* Evaluate one exact recurrence without exposing packed intermediate magnitudes to callers. */
number_t numz_partition(unsigned long n)
{
    if (!number_work_poll())
        return (number_t){0};
    size_t stride = partition_stride(n);
    if (stride == SIZE_MAX || n >= SIZE_MAX / sizeof(uint64_t) / stride) {
        errno = EOVERFLOW;
        return (number_t){0};
    }
    uint64_t *values = calloc((n + 1) * stride, sizeof(*values));
    if (!values)
        return (number_t){0};
    values[0] = 1;
    bool ok = true;
    for (size_t i = 1; ok && i <= n; ++i)
        ok = partition_row(values + i * stride, values, stride, i);
    number_t result = ok && number_work_poll() ?
        num_integer_from_words(values + n * stride, stride, false) : (number_t){0};
    free(values);
    return result;
}
