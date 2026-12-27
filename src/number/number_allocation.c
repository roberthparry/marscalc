/**
 * @file number_allocation.c
 * @brief Bounded thread-local recycling of released numerical owner storage.
 *
 * Integer, rational, floating and Cartesian owners retain independent lifetimes. Their allocator keeps only released
 * blocks, indexed directly by reserved size, with at most 512 KiB of raw allocations per thread.
 * An aligned prefix records each allocation's capacity independently of changing numerical digit
 * counts. Thread-key and process cleanup reclaim idle blocks. Failed cleanup registration retains
 * ordinary allocation and immediate release. Numerical workspaces and separately grown integer digits remain separate.
 */
#include <errno.h>
#include <pthread.h>
#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>
#include <stdlib.h>

#define MARS_NUMBER_SCOPE_INTERNAL_ACCESS
#include "number_scope.h"

typedef struct _allocation_block_t allocation_block_t;
struct _allocation_block_t {
    _Alignas(max_align_t) allocation_block_t *next;
    size_t bytes;
};

enum { ALLOCATION_SMALL_CLASS = 10, ALLOCATION_MAX_CLASS = 18, ALLOCATION_CACHE_BUDGET = 512 * 1024 };

typedef struct {
    allocation_block_t *heads[ALLOCATION_MAX_CLASS + 1];
    size_t retained;
    unsigned occupied;
    int ready;
} allocation_cache_t;

static _Thread_local allocation_cache_t allocation_cache
#if defined(__linux__) && defined(__x86_64__)
    __attribute__((tls_model("initial-exec")))
#endif
    ;
static pthread_once_t allocation_once = PTHREAD_ONCE_INIT;
static pthread_key_t allocation_key;
static bool allocation_cleanup_available;

static void allocation_clear(void *context)
{
    allocation_cache_t *cache = context;
    cache->ready = -1;
    for (unsigned index = 0; index <= ALLOCATION_MAX_CLASS; ++index) {
        allocation_block_t *block = cache->heads[index];
        cache->heads[index] = NULL;
        while (block) {
            allocation_block_t *next = block->next;
            free(block);
            block = next;
        }
    }
    cache->retained = cache->occupied = 0;
}

static void allocation_process_exit(void)
{
    if (allocation_cache.ready > 0) pthread_setspecific(allocation_key, NULL);
    allocation_clear(&allocation_cache);
}

static void allocation_initialise(void)
{
    if (pthread_key_create(&allocation_key, allocation_clear)) return;
    if (atexit(allocation_process_exit)) {
        pthread_key_delete(allocation_key);
        return;
    }
    allocation_cleanup_available = true;
}

static void allocation_prepare(allocation_cache_t *cache)
{
    int saved = errno;
    pthread_once(&allocation_once, allocation_initialise);
    cache->ready = allocation_cleanup_available && !pthread_setspecific(allocation_key, cache) ? 1 : -1;
    errno = saved;
}

/* Verification can discard released storage without affecting independent live numerical lifetimes. */
void num_owned_release_idle_storage(void)
{
    int saved_errno = errno, ready = allocation_cache.ready;
    allocation_clear(&allocation_cache);
    allocation_cache.ready = ready;
    errno = saved_errno;
}

static unsigned allocation_class(size_t bytes)
{
    if (bytes > 1024)
        return bytes <= 2048 ? 11 + (unsigned)((bytes - 1025) / 128) : 0;
    return bytes <= 8 ? 3 : 64u - (unsigned)__builtin_clzll(bytes - 1);
}

static allocation_block_t *allocation_pop(allocation_cache_t *cache, unsigned index)
{
    allocation_block_t *block = cache->heads[index];
    cache->heads[index] = block->next;
    if (!block->next) cache->occupied &= ~(1u << index);
    cache->retained -= sizeof(*block) + block->bytes;
    return block;
}

static __attribute__((cold, noinline)) void *allocation_obtain(allocation_cache_t *cache, unsigned index,
                                                               size_t bytes)
{
    if (index) {
        if (!cache->ready) allocation_prepare(cache);
        if (cache->ready > 0 && cache->heads[index]) return allocation_pop(cache, index) + 1;
        /* Short owners retain power-of-two buckets. Combined wide Cartesian owners use
         * 128-byte steps, avoiding a jump from just over one KiB to a two-KiB allocation. */
        bytes = index <= ALLOCATION_SMALL_CLASS ? (size_t)1 << index : 1024 + (index - 10) * 128;
    }
    if (bytes > SIZE_MAX - sizeof(allocation_block_t)) { errno = EOVERFLOW; return NULL; }
    allocation_block_t *block = malloc(sizeof(*block) + bytes);
    if (!block) return NULL;
    block->bytes = bytes;
    return block + 1;
}

/* Fresh numerical lifetimes may reuse only blocks whose previous owners have already released them. */
void *num_owned_allocate(size_t bytes)
{
    unsigned index = allocation_class(bytes);
    allocation_cache_t *cache = &allocation_cache;
    if (index && cache->ready > 0 && cache->heads[index]) return allocation_pop(cache, index) + 1;
    return allocation_obtain(cache, index, bytes);
}

static void allocation_push(allocation_cache_t *cache, unsigned index, allocation_block_t *block)
{
    block->next = cache->heads[index];
    cache->heads[index] = block;
    cache->occupied |= 1u << index;
    cache->retained += sizeof(*block) + block->bytes;
}

static __attribute__((cold, noinline)) void allocation_release_slow(allocation_cache_t *cache, unsigned index,
                                                                    allocation_block_t *block)
{
    if (index) {
        if (!cache->ready) allocation_prepare(cache);
        if (cache->ready > 0) {
            size_t bytes = sizeof(*block) + block->bytes;
            if (cache->retained > ALLOCATION_CACHE_BUDGET - bytes) {
                int saved = errno;
                do free(allocation_pop(cache, (unsigned)__builtin_ctz(cache->occupied)));
                while (cache->retained > ALLOCATION_CACHE_BUDGET - bytes);
                errno = saved;
            }
            allocation_push(cache, index, block);
            return;
        }
    }
    int saved = errno;
    free(block);
    errno = saved;
}

/* Capacity belongs to the allocation prefix, even after its numerical owner's digit count shrinks. */
void num_owned_release(void *allocation)
{
    if (!allocation) return;
    allocation_block_t *block = (allocation_block_t *)allocation - 1;
    unsigned index = allocation_class(block->bytes);
    allocation_cache_t *cache = &allocation_cache;
    if (index && cache->ready > 0 && cache->retained <= ALLOCATION_CACHE_BUDGET - sizeof(*block) - block->bytes) {
        allocation_push(cache, index, block);
        return;
    }
    allocation_release_slow(cache, index, block);
}
