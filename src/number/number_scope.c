/**
 * @file number_scope.c
 * @brief Thread-local temporary ownership with stable reusable records and an address index.
 *
 * Scopes adopt newly constructed heap values, tolerate their explicit destruction
 * and transfer detached payloads to ordinary ownership. Inline integers and floating
 * values never enter the tracker. Records stay in bounded blocks and are reused after release;
 * open-addressed lookup avoids scanning active scopes or temporary lists.
 * Numerical payloads and scratch arenas retain their existing allocation policies.
 */
#include <errno.h>
#include <stdlib.h>

#include "number-t.h"
#define MARS_SHARED_NUMBER_INTERNAL_ACCESS
#include "number_internal.h"
#define MARS_NUMBER_DISPATCH_INTERNAL_ACCESS
#include "number_dispatch.h"
#define MARS_NUMBER_SCOPE_INTERNAL_ACCESS
#include "number_scope.h"

enum { RECORDS_PER_BLOCK = 128, INITIAL_INDEX_CAPACITY = 64 };

typedef struct _scope_record_t {
    number_t value;
    num_scope_t *owner;
    struct _scope_record_t *next_free;
} scope_record_t;

typedef struct _scope_block_t {
    struct _scope_block_t *next;
    size_t used;
    scope_record_t records[RECORDS_PER_BLOCK];
} scope_block_t;

typedef struct _scope_slot_t {
    const void *payload;
    scope_record_t *record;
} scope_slot_t;

struct _num_scope_t {
    num_scope_t *previous;
    scope_block_t *blocks;
    scope_record_t *free_records;
    size_t owned_values;
    size_t block_count;
};

_Thread_local num_scope_t *num_scope_current;
static _Thread_local unsigned suspend_depth;
static _Thread_local scope_slot_t *scope_index;
static _Thread_local size_t index_capacity, index_used, index_live;

static size_t payload_hash(const void *payload)
{
    uintptr_t bits = (uintptr_t)payload;
    return (size_t)((bits >> 4) ^ (bits >> 17) ^ (bits >> 31));
}

static scope_slot_t *find_slot(const void *payload)
{
    if (!index_capacity)
        return NULL;
    size_t slot = payload_hash(payload) & (index_capacity - 1);
    /* Runtime allocation addresses cannot have a static perfect hash; occupancy stays below 75 per cent. */
    while (scope_index[slot].payload) {
        if (scope_index[slot].payload == payload)
            return scope_index + slot;
        slot = (slot + 1) & (index_capacity - 1);
    }
    return NULL;
}

static bool ensure_index(void)
{
    if (index_capacity && index_used < index_capacity - index_capacity / 4)
        return true;
    size_t capacity = index_capacity ? index_capacity : INITIAL_INDEX_CAPACITY;
    if (index_live >= capacity / 2) {
        if (capacity > SIZE_MAX / 2) {
            errno = EOVERFLOW;
            return false;
        }
        capacity *= 2;
    }
    if (capacity > SIZE_MAX / sizeof(*scope_index)) {
        errno = EOVERFLOW;
        return false;
    }
    scope_slot_t *grown = calloc(capacity, sizeof(*grown));
    if (!grown)
        return false;
    for (size_t i = 0; i < index_capacity; ++i) {
        if (!scope_index[i].record)
            continue;
        size_t slot = payload_hash(scope_index[i].payload) & (capacity - 1);
        while (grown[slot].payload)
            slot = (slot + 1) & (capacity - 1);
        grown[slot] = scope_index[i];
    }
    free(scope_index);
    scope_index = grown;
    index_capacity = capacity;
    index_used = index_live;
    return true;
}

static void remove_record(scope_slot_t *slot)
{
    scope_record_t *record = slot->record;
    num_scope_t *owner = record->owner;
    slot->record = NULL;
    record->value = (number_t){0};
    record->next_free = owner->free_records;
    owner->free_records = record;
    --owner->owned_values;
    --index_live;
}

/* Enter a thread-local scope without allocating tracking blocks for inline-only work. */
num_scope_t *num_scope_enter(void)
{
    num_scope_t *scope = calloc(1, sizeof(*scope));
    if (!scope)
        return NULL;
    scope->previous = num_scope_current;
    num_scope_current = scope;
    return scope;
}

/* Reclaim each remaining heap owner once, then release scope records and the outermost address index. */
void num_scope_leave(num_scope_t **scope_ptr)
{
    if (!scope_ptr || !*scope_ptr)
        return;
    num_scope_t *scope = *scope_ptr;
    if (scope != num_scope_current) {
        errno = EINVAL;
        return;
    }
    scope_block_t *block = scope->blocks;
    while (block) {
        scope_block_t *next = block->next;
        for (size_t i = block->used; i-- > 0;) {
            scope_record_t *record = &block->records[i];
            if (!num_is_valid(record->value))
                continue;
            number_t value = record->value;
            num_scope_forget(num_payload(&value));
            num_destroy(&value);
        }
        free(block);
        block = next;
    }
    num_scope_current = scope->previous;
    free(scope);
    *scope_ptr = NULL;
    if (!num_scope_current) {
        free(scope_index);
        scope_index = NULL;
        index_capacity = index_used = index_live = 0;
    }
}

/* Inspect only the calling thread's implicit lifetime boundary. */
bool num_scope_is_active(void)
{
    return num_scope_current != NULL && !suspend_depth;
}

/* Temporarily keep new owners outside automatic lifetime tracking on the current thread. */
num_scope_t *number_scope_suspend(void)
{
    ++suspend_depth;
    return num_scope_current;
}

/* Restore the preceding tracking policy after a matched suspension. */
void number_scope_resume(num_scope_t *scope)
{
    (void)scope;
    if (suspend_depth)
        --suspend_depth;
}

/* Pair compiler-managed lexical cleanup with the same explicit resume operation. */
void num_scope_resume_cleanup(num_scope_t **scope)
{
    number_scope_resume(scope ? *scope : NULL);
}

/* Transfer the existing owner out of every scope without copying independently stored integer digits. */
number_t num_scope_detach(number_t value)
{
    const number_backend_t *backend = num_backend_of(&value);
    if (num_scope_current && backend && !backend->primitive && !backend->inline_payload)
        num_scope_forget(num_payload(&value));
    return value;
}

/* Transfer a function result into its caller's automatic lifetime boundary. */
number_t number_scope_result(num_scope_t **scope, number_t value)
{
    value = num_scope_detach(value);
    num_scope_leave(scope);
    if (!num_scope_register(value)) num_destroy(&value);
    return value;
}

/* Adopt a heap owner transactionally; inline values and duplicate aliases need no additional records. */
bool num_scope_register(number_t value)
{
    const number_backend_t *backend = num_backend_of(&value);
    if (!num_scope_current || suspend_depth || !backend || backend->primitive || value.storage[1])
        return true;
    const void *payload = num_payload(&value);
    scope_slot_t *existing = find_slot(payload);
    if (existing && existing->record)
        return true;
    if (!ensure_index())
        return false;
    num_scope_t *scope = num_scope_current;
    scope_record_t *record = scope->free_records;
    if (record) {
        scope->free_records = record->next_free;
    } else {
        scope_block_t *block = scope->blocks;
        if (!block || block->used == RECORDS_PER_BLOCK) {
            block = calloc(1, sizeof(*block));
            if (!block)
                return false;
            block->next = scope->blocks;
            scope->blocks = block;
            ++scope->block_count;
        }
        record = &block->records[block->used++];
    }
    size_t slot = payload_hash(payload) & (index_capacity - 1);
    while (scope_index[slot].record)
        slot = (slot + 1) & (index_capacity - 1);
    if (!scope_index[slot].payload)
        ++index_used;
    *record = (scope_record_t){.value = value, .owner = scope};
    scope_index[slot] = (scope_slot_t){payload, record};
    ++scope->owned_values;
    ++index_live;
    return true;
}

/* Remove ownership before a concrete backend releases storage, including reused allocator addresses. */
void num_scope_forget(const void *payload)
{
    scope_slot_t *slot = payload ? find_slot(payload) : NULL;
    if (slot && slot->record)
        remove_record(slot);
}

/* Copy narrow ownership counters without exposing stable records or index slots. */
bool num_scope_inspect(const num_scope_t *scope, num_scope_view_t *view)
{
    if (!view)
        return false;
    *view = (num_scope_view_t){scope ? scope->owned_values : 0, scope ? scope->block_count : 0,
                              index_live, index_capacity};
    return true;
}
