/**
 * @file numz_storage.c
 * @brief Integer descriptors, transactional digit growth and reusable scratch arenas.
 *
 * Descriptors distinguish borrowed and owned digits. Reference-counted
 * arenas provide stable nested scratch spans, retained separately from
 * persistent digits. Neither representation enters the public API.
 * A supported allocator profile reuses at most one empty 32-byte owning
 * control per thread. Its offset preserves the descriptor's eight-byte
 * alignment and distinguishes it from adjacent digit allocations. Digits
 * remain independently owned; thread and process exit reclaim idle controls.
 * One separately tracked released adjacent span, bounded to roughly one KiB,
 * may also be reused. Its bytes carry no live numerical value and every new
 * owner initialises its descriptor before interpreting any digits. Other adjacent owners use
 * Number's shared bounded raw allocation pool; immutable capacity prefixes remain independent
 * of integer metadata. Separately grown digits and standalone descriptors retain ordinary allocation.
 */
#include <errno.h>
#include <pthread.h>
#include <stddef.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

#include "number-t.h"
#define MARS_NUMBER_SCOPE_INTERNAL_ACCESS
#include "number_scope.h"
#define MARS_NUMZ_ARENA_INTERNAL_ACCESS
#include "numz_arena.h"
#define MARS_NUMZ_STORAGE_INTERNAL_ACCESS
#include "numz_storage_internal.h"
#if defined(MARS_NUMZ_TEST_FIXTURES)
#define MARS_NUMZ_TEST_INTERNAL_ACCESS
#include "numz_test.h"
#endif

_Thread_local void *numz_control_idle = (void *)(uintptr_t)1;
_Thread_local void *numz_adjacent_idle = (void *)(uintptr_t)1;
_Thread_local size_t numz_adjacent_bytes;
static _Thread_local int control_cache_ready;
static pthread_once_t control_cache_once = PTHREAD_ONCE_INIT;
static pthread_key_t control_cache_key;
static bool control_cache_available;

static void control_cache_clear(void *context)
{
    int *ready = context;
    void *idle = numz_control_idle;
    numz_control_idle = (void *)(uintptr_t)1;
    *ready = -1;
    if ((uintptr_t)idle > 1)
        free((unsigned char *)idle - 8);
    idle = numz_adjacent_idle;
    numz_adjacent_idle = (void *)(uintptr_t)1;
    numz_adjacent_bytes = 0;
    if ((uintptr_t)idle > 1)
        num_owned_release(idle);
}

static void control_cache_exit(void)
{
    control_cache_clear(&control_cache_ready);
}

#if defined(MARS_NUMZ_TEST_FIXTURES)
/* Allocation-failure fixtures start with empty idle slots while retaining ordinary cache behaviour. */
void numz_test_release_idle_storage(void)
{
    int ready = control_cache_ready;
    control_cache_clear(&control_cache_ready);
    control_cache_ready = ready;
    if (ready > 0) {
        numz_control_idle = NULL;
        numz_adjacent_idle = NULL;
    }
    num_owned_release_idle_storage();
}
#endif

static void control_cache_initialise(void)
{
    if (pthread_key_create(&control_cache_key, control_cache_clear))
        return;
    if (atexit(control_cache_exit)) {
        pthread_key_delete(control_cache_key);
        return;
    }
    control_cache_available = true;
}

static void control_cache_prepare(void)
{
    int saved = errno;
    pthread_once(&control_cache_once, control_cache_initialise);
    control_cache_ready = control_cache_available &&
        !pthread_setspecific(control_cache_key, &control_cache_ready) ? 1 : -1;
    numz_control_idle = control_cache_ready > 0 ? NULL : (void *)(uintptr_t)1;
    numz_adjacent_idle = control_cache_ready > 0 ? NULL : (void *)(uintptr_t)1;
    errno = saved;
}

/* Only empty control blocks are reused; every numerical digit span retains independent ownership. */
void *numz_control_allocate(size_t bytes)
{
    if (sizeof(uintptr_t) != 8 || _Alignof(max_align_t) < 16 || bytes != 32)
        return num_owned_allocate(bytes);
    if (!control_cache_ready)
        control_cache_prepare();
    if (control_cache_ready < 0)
        return num_owned_allocate(bytes);
    if (numz_control_idle) {
        void *control = numz_control_idle;
        numz_control_idle = NULL;
        return control;
    }
    unsigned char *storage = malloc(bytes + 8);
    return storage ? storage + 8 : NULL;
}

/* The offset is valid eight-byte object alignment and distinguishes dedicated controls from adjacent digits. */
void numz_control_release(void *control)
{
    if (sizeof(uintptr_t) == 8 && _Alignof(max_align_t) >= 16 && ((uintptr_t)control & 8)) {
        if (!numz_control_idle) {
            numz_control_idle = control;
            return;
        }
        free((unsigned char *)control - 8);
    } else
        num_owned_release(control);
}

/* Reuse raw released storage only after its previous numerical lifetime has ended. */
void *numz_adjacent_allocate(size_t bytes)
{
    if (bytes > NUMZ_ADJACENT_CACHE_LIMIT)
        return num_owned_allocate(bytes);
    if (!control_cache_ready)
        control_cache_prepare();
    if ((uintptr_t)numz_adjacent_idle > 1) {
        void *storage = numz_adjacent_idle;
        numz_adjacent_idle = NULL;
        if (numz_adjacent_bytes >= bytes)
            return storage;
        num_owned_release(storage);
        numz_adjacent_bytes = 0;
    }
    return num_owned_allocate(bytes);
}

/* A bounded idle span has no live value; allocation failure cannot be introduced by release. */
void numz_adjacent_release(void *allocation, size_t bytes)
{
    if (allocation && bytes <= NUMZ_ADJACENT_CACHE_LIMIT && !numz_adjacent_idle) {
        numz_adjacent_bytes = bytes;
        numz_adjacent_idle = allocation;
    } else
        num_owned_release(allocation);
}

/*
 * Independent descriptor allocation, borrowed digit storage and transactional growth.
 *
 * Internal numerical algorithms initialise stack descriptors over bounded buffers
 * or arena spans and reserve heap digits only when required. Clear releases owned
 * digits independently of the descriptor's lifetime; free additionally releases
 * an explicitly allocated descriptor. No public handle, scratch arena or automatic
 * cleanup tracker retains a pointer to caller-owned descriptor storage.
 */
/* Allocate only a descriptor; zero needs no writable digit span. */
numz_t *numz_alloc(void)
{
    numz_t *value = malloc(sizeof(*value));
    if (value)
        numz_init(value);
    return value;
}

/* Release only independently owned digits, leaving caller storage untouched. */
void numz_clear(numz_t *value)
{
    if (!value)
        return;
    if (value->owns_words)
        free(value->words);
    numz_init(value);
}

/* Only explicitly allocated descriptors are released by this operation. */
void numz_free(numz_t *value)
{
    numz_clear(value);
    free(value);
}

static __attribute__((cold, noinline)) bool grow_digits(numz_t *value, size_t count)
{
    if (count > SIZE_MAX / sizeof(uint64_t)) {
        errno = EOVERFLOW;
        return false;
    }
    if (count < 2)
        count = 2;
    uint64_t *words = malloc(count * sizeof(*words));
    if (!words)
        return false;
    if (value->used)
        memcpy(words, value->words, value->used * sizeof(*words));
    if (value->owns_words)
        free(value->words);
    value->words = words;
    value->capacity = count;
    value->owns_words = true;
    return true;
}

/* Retain the numerical value transactionally when acquiring independent digits. */
bool numz_reserve(numz_t *value, size_t count)
{
    if (!value) {
        errno = EINVAL;
        return false;
    }
    return count <= value->capacity || grow_digits(value, count);
}

/*
 * Reference-counted caller-owned scratch arena with stable nested word spans.
 *
 * A small inline block handles initial work without another allocation. Larger
 * blocks grow geometrically and never move live spans. The current block and
 * largest cached block provide constant-time reuse without searching a list.
 * Stack-owned scopes restore positions in LIFO order. Numerical values retain
 * the arena for temporary work but own their persistent digits separately.
 * Explicit trimming releases cached blocks only while idle. No global state,
 * optional instructions, numerical dependencies or project macros are used.
 */
enum { ARENA_INLINE_WORDS = 64 };

struct _numz_arena_block_t {
    uint64_t *words;
    size_t capacity;
    size_t used;
    numz_arena_block_t *next;
};

_Static_assert(sizeof(numz_arena_block_t) % 16 == 0, "arena block prefix preserves word alignment");

struct _number_arena_t {
    numz_arena_block_t initial;
    numz_arena_block_t *current;
    numz_arena_block_t *largest;
    numz_arena_scope_t *active;
    size_t references;
    size_t reserved_words;
    size_t limit_words;
    size_t live_words;
    size_t peak_words;
    size_t blocks;
    size_t allocations;
    _Alignas(16) uint64_t inline_words[ARENA_INLINE_WORDS];
};

static void free_heap_blocks(number_arena_t *arena)
{
    numz_arena_block_t *block = arena->initial.next;
    while (block) {
        numz_arena_block_t *next = block->next;
        free(block);
        block = next;
    }
    arena->initial.next = NULL;
}

/* Create an independently owned arena with no numerical values or heap blocks. */
number_arena_t *num_arena_new(void)
{
    number_arena_t *arena = aligned_alloc(16, sizeof(*arena));
    if (!arena)
        return NULL;
    memset(arena, 0, sizeof(*arena));
    arena->initial.words = arena->inline_words;
    arena->initial.capacity = ARENA_INLINE_WORDS;
    arena->current = arena->largest = &arena->initial;
    arena->references = 1;
    arena->reserved_words = ARENA_INLINE_WORDS;
    arena->limit_words = SIZE_MAX / sizeof(uint64_t);
    arena->blocks = 1;
    return arena;
}

/* Release one owner; persistent values are never stored in the cached blocks. */
void num_arena_free(number_arena_t *arena)
{
    if (!arena || --arena->references)
        return;
    free_heap_blocks(arena);
    free(arena);
}

/* Report only retained scratch-buffer bytes, excluding control metadata. */
size_t num_arena_capacity(const number_arena_t *arena)
{
    return arena ? arena->reserved_words * sizeof(uint64_t) : 0;
}

/* Change the scratch budget without reclaiming storage or touching live work. */
bool num_arena_set_limit(number_arena_t *arena, size_t bytes)
{
    if (!arena || arena->active || bytes / sizeof(uint64_t) < arena->reserved_words)
        return false;
    arena->limit_words = bytes / sizeof(uint64_t);
    return true;
}

/* Reclaim all idle heap blocks while retaining the small inline buffer. */
bool num_arena_trim(number_arena_t *arena)
{
    if (!arena || arena->active)
        return false;
    free_heap_blocks(arena);
    arena->initial.used = 0;
    arena->current = arena->largest = &arena->initial;
    arena->reserved_words = ARENA_INLINE_WORDS;
    arena->blocks = 1;
    return true;
}

bool numz_arena_retain(number_arena_t *arena)
{
    if (!arena)
        return true;
    if (arena->references == SIZE_MAX)
        return false;
    ++arena->references;
    return true;
}

static numz_arena_block_t *grow_block(number_arena_t *arena, size_t count)
{
    size_t available = arena->limit_words - arena->reserved_words;
    size_t maximum = (SIZE_MAX - sizeof(numz_arena_block_t)) / sizeof(uint64_t);
    if (count > available || count > maximum)
        return NULL;
    size_t previous = arena->largest->capacity;
    size_t capacity = previous <= available / 2 && previous <= maximum / 2 ? 2 * previous : previous;
    if (capacity < count)
        capacity = count;
    capacity += capacity & 1;
    if (capacity > available || capacity > maximum)
        return NULL;
    numz_arena_block_t *block = aligned_alloc(16, sizeof(*block) + capacity * sizeof(uint64_t));
    if (!block)
        return NULL;
    block->words = (uint64_t *)(block + 1);
    block->capacity = capacity;
    block->used = 0;
    block->next = NULL;
    arena->largest->next = block;
    arena->largest = block;
    arena->reserved_words += capacity;
    ++arena->blocks;
    ++arena->allocations;
    return block;
}

bool numz_arena_acquire(number_arena_t *arena, size_t count, numz_arena_scope_t *scope)
{
    if (!arena || !scope || scope->arena || arena->references == SIZE_MAX ||
        count > arena->limit_words || count > SIZE_MAX - arena->live_words)
        return false;
    numz_arena_block_t *previous = arena->current;
    size_t previous_used = previous->used;
    numz_arena_block_t *block = previous;
    size_t first = (previous_used + 1) & ~(size_t)1;
    if (count && (first > block->capacity || count > block->capacity - first)) {
        block = arena->largest;
        if (block == previous || count > block->capacity) {
            block = grow_block(arena, count);
            if (!block)
                return false;
        }
        first = 0;
    }
    scope->words = count ? block->words + first : NULL;
    scope->arena = arena;
    scope->parent = arena->active;
    scope->previous_block = previous;
    scope->previous_used = previous_used;
    scope->previous_live = arena->live_words;
    block->used = count ? first + count : previous_used;
    arena->current = block;
    arena->active = scope;
    ++arena->references;
    arena->live_words += count;
    if (arena->live_words > arena->peak_words)
        arena->peak_words = arena->live_words;
    return true;
}

bool numz_arena_release(numz_arena_scope_t *scope)
{
    if (!scope || !scope->arena || scope->arena->active != scope)
        return false;
    number_arena_t *arena = scope->arena;
    arena->active = scope->parent;
    arena->current = scope->previous_block;
    arena->current->used = scope->previous_used;
    arena->live_words = scope->previous_live;
    if (!arena->active) {
        arena->current = arena->largest;
        arena->current->used = 0;
    }
    *scope = (numz_arena_scope_t){0};
    num_arena_free(arena);
    return true;
}

bool numz_arena_inspect(const number_arena_t *arena, numz_arena_view_t *view)
{
    if (!arena || !view)
        return false;
    *view = (numz_arena_view_t){arena->reserved_words, arena->live_words, arena->peak_words,
                              arena->blocks, arena->allocations, arena->references};
    return true;
}
