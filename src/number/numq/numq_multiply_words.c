/**
 * @file numq_multiply_words.c
 * @brief Portable full-word rational cross-cancellation and exact product capture.
 *
 * Unit cross factors retain their original components; other factors divide exactly before native
 * double-word multiplication. The selected integer GCD kernel and final rational owner are shared,
 * without intermediate numerical allocations. An equivalent assembly trial is retained as evidence;
 * it did not improve the measured complete-lifetime result over this implementation.
 */
#include "number-t.h"
#define MARS_NUMBER_INTEGER_INTERNAL_ACCESS
#include "number_integer.h"
#define MARS_NUMQ_ARITHMETIC_INTERNAL_ACCESS
#include "numq_arithmetic.h"

/* Retain exact reduced components and allocate only the final rational owner. */
numq_t *numq_multiply_words(uint64_t left_n, uint64_t left_d, uint64_t right_n, uint64_t right_d, bool negative)
{
    uint64_t first = num_integer_gcd_word(left_n, right_d);
    uint64_t second = num_integer_gcd_word(right_n, left_d);
    if (first != 1) {
        left_n /= first;
        right_d /= first;
    }
    if (second != 1) {
        right_n /= second;
        left_d /= second;
    }
    return numq_capture_pair((unsigned __int128)left_n * right_n,
                             (unsigned __int128)left_d * right_d, negative);
}
