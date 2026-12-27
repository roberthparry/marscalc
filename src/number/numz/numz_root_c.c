/**
 * @file numz_root_c.c
 * @brief Exact integer Newton square roots for the portable one- and two-word backend.
 *
 * Iteration begins above the real root. Monotone integer refinement stops at the
 * floor root without multiplication overflow, approximation or numerical dependencies.
 */
#include <stdint.h>

#define MARS_NUMZ_ROOT_INTERNAL_ACCESS
#include "numz_root.h"

/* An exact bit-length upper bound makes every subsequent Newton step safe. */
uint64_t numz_isqrt_word(uint64_t value)
{
    if (!value)
        return 0;
    unsigned bits = 64u - (unsigned)__builtin_clzll(value);
    uint64_t root = UINT64_C(1) << ((bits + 1) / 2);
    for (;;) {
        uint64_t next = (root + value / root) / 2;
        if (next >= root)
            return root;
        root = next;
    }
}

/* The high-word root supplies a strict upper bound for a full two-word root. */
uint64_t numz_isqrt_pair(uint64_t low, uint64_t high)
{
    if (!high)
        return numz_isqrt_word(low);
    unsigned __int128 value = ((unsigned __int128)high << 64) | low;
    unsigned __int128 root = ((unsigned __int128)numz_isqrt_word(high) + 1) << 32;
    for (;;) {
        unsigned __int128 next = (root + value / root) / 2;
        if (next >= root)
            return (uint64_t)root;
        root = next;
    }
}
