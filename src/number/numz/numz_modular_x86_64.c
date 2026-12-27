/**
 * @file numz_modular_x86_64.c
 * @brief Loader selection of baseline and dual-carry Montgomery cancellation.
 *
 * Public operand widths retain one fixed cancellation schedule. CPUs with both BMI2 and ADX
 * select the independent carry-chain implementation; other CPUs retain the complete baseline.
 * Selection occurs at load time, without feature queries inside modular arithmetic loops.
 * The portable backend supplies the same numerical contract in numz_modular_c.c.
 */
#define MARS_NUMZ_MODULAR_INTERNAL_ACCESS
#include "numz_modular.h"

typedef void (*modular_reduction_t)(uint64_t *, uint64_t *, const uint64_t *, size_t, uint64_t);

static modular_reduction_t reduction_resolve(void)
{
    __builtin_cpu_init();
    return __builtin_cpu_supports("bmi2") && __builtin_cpu_supports("adx") ?
        numz_montgomery_reduce_adx : numz_montgomery_reduce_baseline;
}

static modular_reduction_t relaxed_reduction_resolve(void)
{
    __builtin_cpu_init();
    return __builtin_cpu_supports("bmi2") && __builtin_cpu_supports("adx") ?
        numz_montgomery_reduce_relaxed_adx : numz_montgomery_reduce_baseline;
}

/* Both selected entries preserve the same fixed-width cancellation and masked publication contract. */
void numz_montgomery_reduce(uint64_t *, uint64_t *, const uint64_t *, size_t, uint64_t)
    __attribute__((ifunc("reduction_resolve")));

/* Ordinary powers need congruence and the radix bound; final publication performs canonical reduction. */
void numz_montgomery_reduce_relaxed(uint64_t *, uint64_t *, const uint64_t *, size_t, uint64_t)
    __attribute__((ifunc("relaxed_reduction_resolve")));
