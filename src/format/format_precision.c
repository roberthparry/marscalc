/**
 * @file format_precision.c
 * @brief Atomically publish the shared global significant-digit budget used by wildcard mask runs.
 *
 * Stores only a binary precision count. Mathematical types and their arithmetic remain owned by their modules;
 * number's existing precision setter supplies updates through the controlled precision facade.
 */
#include <math.h>
#include <stdatomic.h>

#define MARS_FORMAT_INTERNAL_ACCESS
#include "format_precision.h"

static _Atomic size_t fmt_precision_bits = FMT_DEFAULT_PRECISION_BITS;

void fmt_precision_set_bits(size_t bits)
{
    atomic_store_explicit(&fmt_precision_bits, bits, memory_order_relaxed);
}

size_t fmt_precision_digits(void)
{
    size_t bits = atomic_load_explicit(&fmt_precision_bits, memory_order_relaxed);
    size_t digits = (size_t)floor((double)bits * 0.3010299956639812);
    return digits ? digits : 1u;
}
