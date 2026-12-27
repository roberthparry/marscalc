/**
 * @file number_random.c
 * @brief Native pseudo-random integer streams, automatic seeding and stress patterns.
 *
 * SplitMix64 expands a seed for xoshiro256**. Bounded integers use rejection,
 * avoiding modulo bias. Real distributions reuse an inline per-thread state seeded from operating-system
 * entropy through the controlled random-stream interface in number_random_normal.c.
 * These streams are intentionally not cryptographic.
 */
#include <errno.h>
#include <pthread.h>
#include <sched.h>
#include <stdatomic.h>
#include <stdlib.h>
#include <string.h>
#include <sys/random.h>
#include <sys/types.h>
#include <unistd.h>

#include "number-t.h"
#define MARS_NUMBER_INTEGER_INTERNAL_ACCESS
#include "number_integer.h"
#define MARS_NUMBER_NUMERIC_INTERNAL_ACCESS
#include "number_numeric.h"
#define MARS_NUMBER_RANDOM_INTERNAL_ACCESS
#include "number_random.h"

struct _num_random_t {
    uint64_t state[4];
};

static _Thread_local num_random_t automatic_stream;
static _Thread_local bool automatic_ready;
static _Atomic uint64_t automatic_registration;

/* Only the surviving thread's inline stream needs invalidating in the forked process. */
static void automatic_after_fork(void)
{
    automatic_ready = false;
}

/* Registration is retryable after allocation failure. A busy publication carries its process ID,
 * so a child forked during first registration can retry instead of inheriting an abandoned lock. */
static bool automatic_register(void)
{
    uint64_t state = atomic_load_explicit(&automatic_registration, memory_order_acquire);
    if ((state & 3) == 2)
        return true;
    uint64_t process = (uint64_t)(unsigned long)getpid(), building = (process << 2) | 1;
    for (;;) {
        if ((state & 3) == 2)
            return true;
        if (state && state >> 2 == process) {
            sched_yield();
            state = atomic_load_explicit(&automatic_registration, memory_order_acquire);
            continue;
        }
        if (!atomic_compare_exchange_weak_explicit(&automatic_registration, &state, building,
                                                    memory_order_acq_rel, memory_order_acquire))
            continue;
        int status = pthread_atfork(NULL, NULL, automatic_after_fork);
        atomic_store_explicit(&automatic_registration, status ? 0 : building + 1, memory_order_release);
        if (status)
            errno = status;
        return !status;
    }
}

static uint64_t rotate(uint64_t value, unsigned bits)
{
    return (value << bits) | (value >> (64 - bits));
}

uint64_t num_random_word(num_random_t *random)
{
    uint64_t *s = random->state, result = rotate(s[1] * 5, 7) * 9, t = s[1] << 17;
    s[2] ^= s[0];
    s[3] ^= s[1];
    s[1] ^= s[2];
    s[0] ^= s[3];
    s[2] ^= t;
    s[3] = rotate(s[3], 45);
    return result;
}

/* Keep one inline stream per thread; a child process must not inherit its parent's next draw. */
static bool automatic_seed(void)
{
    if (automatic_ready)
        return true;
    if (!automatic_register())
        return false;
    uint64_t seed[4];
    do {
        size_t filled = 0;
        while (filled < sizeof(seed)) {
            ssize_t count = getrandom((unsigned char *)seed + filled, sizeof(seed) - filled, 0);
            if (count < 0) {
                if (errno == EINTR)
                    continue;
                return false;
            }
            if (!count) {
                errno = EIO;
                return false;
            }
            filled += (size_t)count;
        }
    } while (!(seed[0] | seed[1] | seed[2] | seed[3]));
    memcpy(automatic_stream.state, seed, sizeof(seed));
    automatic_ready = true;
    return true;
}

/* Share seeding and fork invalidation with every automatic real distribution. */
num_random_t *num_random_automatic_stream(void)
{
    return automatic_seed() ? &automatic_stream : NULL;
}

/* Expand the complete seed without depending on process-global state or external engines. */
num_random_t *num_random_new(uint64_t seed)
{
    num_random_t *random = malloc(sizeof(*random));
    if (!random)
        return NULL;
    for (unsigned i = 0; i < 4; ++i) {
        uint64_t z = (seed += UINT64_C(0x9e3779b97f4a7c15));
        z = (z ^ (z >> 30)) * UINT64_C(0xbf58476d1ce4e5b9);
        z = (z ^ (z >> 27)) * UINT64_C(0x94d049bb133111eb);
        random->state[i] = z ^ (z >> 31);
    }
    return random;
}

/* Generator ownership is separate from numerical temporary scopes. */
void num_random_free(num_random_t *random)
{
    free(random);
}

/* Capture uniform words, masking only the unused high bits. */
number_t num_random_bits(num_random_t *random, size_t bits)
{
    if (!random || bits > SIZE_MAX - 63) {
        errno = EINVAL;
        return (number_t){0};
    }
    size_t count = (bits + 63) / 64;
    if (count > SIZE_MAX / sizeof(uint64_t)) {
        errno = EOVERFLOW;
        return (number_t){0};
    }
    uint64_t small[4] = {0}, *words = count <= 4 ? small : malloc(count * sizeof(*words));
    if (!words)
        return (number_t){0};
    for (size_t i = 0; i < count; ++i)
        words[i] = num_random_word(random);
    if (bits % 64)
        words[count - 1] &= (UINT64_C(1) << (bits % 64)) - 1;
    number_t result = num_integer_from_words(words, count, false);
    if (words != small)
        free(words);
    return result;
}

/* Rejection preserves uniformity even when the bound is not a power of two. */
number_t num_random_below(num_random_t *random, number_t bound)
{
    if (!random || !num_integer_storage(bound) || num_sign(bound) <= 0) {
        errno = EDOM;
        return (number_t){0};
    }
    size_t bits = num_bit_length(bound);
    if (num_is_one(bound))
        return num_new();
    for (;;) {
        number_t value = num_random_bits(random, bits);
        if (!num_is_valid(value) || num_lt(value, bound))
            return value;
        num_destroy(&value);
    }
}

/* Stress long carry chains with non-uniform alternating bit runs and a set high bit. */
number_t num_random_runs(num_random_t *random, size_t bits)
{
    if (!random || bits > SIZE_MAX - 63) {
        errno = EINVAL;
        return (number_t){0};
    }
    size_t count = (bits + 63) / 64;
    uint64_t *words = calloc(count ? count : 1, sizeof(*words));
    if (!words)
        return (number_t){0};
    size_t position = bits;
    bool set = true;
    while (position) {
        size_t run = 1 + num_random_word(random) % 128;
        if (run > position)
            run = position;
        while (run) {
            size_t width = (position - 1) % 64 + 1;
            if (width > run)
                width = run;
            if (set) {
                uint64_t mask = width == 64 ? UINT64_MAX : (UINT64_C(1) << width) - 1;
                words[(position - 1) / 64] |= mask << ((position - width) % 64);
            }
            position -= width;
            run -= width;
        }
        set = !set;
    }
    number_t result = num_integer_from_words(words, count, false);
    free(words);
    return result;
}
