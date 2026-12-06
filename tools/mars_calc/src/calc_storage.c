/**
 * @file calc_storage.c
 * @brief Bounded reads and atomic private file replacement for calculator persistence.
 *
 * Shares staging, syncing and cleanup between preferences and full session snapshots. Missing reads never
 * create storage. Each successful write replaces one record rather than appending a log or database history.
 */
#include <errno.h>
#include <string.h>

#include "file-t.h"
#include "format-t.h"
#define MARS_SHARED_CALC_INTERNAL_ACCESS
#include "calc_storage_internal.h"

static string_t *storage_prefix(const char *bytes, size_t length)
{
    string_t *text = string_new();
    if (text && string_append_bytes(text, bytes, length) != 0) {
        string_free(text);
        text = NULL;
    }
    return text;
}

static bool storage_sync_directory(file_t *directory)
{
    bool ok = file_open_directory(directory);
    if (ok) {
        ok = file_sync(directory, false);
        ok = file_close(directory) && ok;
    }
    return ok;
}

static size_t storage_existing_parent(const string_t *parent)
{
    const char *bytes = string_c_str(parent);
    size_t length = string_byte_length(parent);
    for (;;) {
        string_t *path = storage_prefix(bytes, length);
        file_t *directory = path ? file_new(path) : NULL;
        file_info_t *info = directory ? file_get_info(directory) : NULL;
        bool found = info && file_info_type(info) == FILE_TYPE_DIRECTORY;
        bool missing = directory && !info && file_last_error(directory) == ENOENT;
        file_info_free(info);
        file_free(directory);
        string_free(path);
        if (found)
            return length;
        if (!missing || length <= 1)
            return 0;
        while (length > 1 && bytes[--length] != '/') {}
    }
}

static bool storage_create_parents(const string_t *parent, size_t existing)
{
    const char *bytes = string_c_str(parent);
    size_t length = string_byte_length(parent);
    for (size_t i = existing + 1; i <= length; ++i) {
        if (i < length && bytes[i] != '/')
            continue;
        string_t *path = storage_prefix(bytes, i);
        file_t *directory = path ? file_new(path) : NULL;
        bool ok = directory && file_create_directory(directory, 0700, false);
        file_free(directory);
        string_free(path);
        if (!ok)
            return false;
    }
    return true;
}

static bool storage_sync_parents(const string_t *parent, size_t existing)
{
    size_t length = string_byte_length(parent);
    const char *bytes = string_c_str(parent);
    bool ok = true;
    while (ok) {
        string_t *path = storage_prefix(bytes, length);
        file_t *directory = path ? file_new(path) : NULL;
        ok = directory && storage_sync_directory(directory);
        file_free(directory);
        string_free(path);
        /* Sync new directory entries and their existing anchor, without opening unrelated ancestors. */
        if (length <= existing)
            break;
        while (length > 1 && bytes[--length] != '/') {}
        if (!length)
            length = 1;
    }
    return ok;
}

static bool storage_open_private(file_t *output)
{
    if (!file_open(output, FILE_MODE_CREATE_NEW, FILE_ACCESS_WRITE))
        return false;
    /* Apply permissions through a closed path handle before syncing the writer's data and metadata. */
    file_t *permissions = file_new_cstr(file_path(output));
    bool ok = permissions && file_chmod(permissions, 0600);
    file_free(permissions);
    return ok;
}

bool calc_storage_read(const string_t *path, size_t limit, string_t **text)
{
    if (!path || !text || *text || string_c_str(path)[0] != '/')
        return false;
    file_t *file = file_new(path);
    if (!file)
        return false;
    if (!file_open_read(file)) {
        bool missing = file_last_error(file) == ENOENT;
        file_free(file);
        return missing;
    }
    string_t *record = string_new();
    bool ok = record != NULL;
    char buffer[4096];
    while (ok) {
        size_t count = 0;
        ok = file_read(file, buffer, sizeof buffer, &count);
        if (!ok || !count)
            break;
        ok = count <= limit - string_byte_length(record) &&
             string_append_bytes(record, buffer, count) >= 0;
    }
    ok = file_close(file) && ok;
    file_free(file);
    ok = ok && !memchr(string_c_str(record), 0, string_byte_length(record));
    if (ok)
        *text = record;
    else
        string_free(record);
    return ok;
}

bool calc_storage_write(const string_t *path, const string_t *text)
{
    const char *bytes = path ? string_c_str(path) : "", *separator = strrchr(bytes, '/');
    if (!text || *bytes != '/' || !separator || !separator[1])
        return false;
    size_t length = (size_t)(separator - bytes);
    string_t *parent = length ? storage_prefix(bytes, length) : string_new_with("/");
    file_t *directory = parent ? file_new(parent) : NULL;
    size_t existing = parent ? storage_existing_parent(parent) : 0;
    bool ok = directory && existing && storage_create_parents(parent, existing) && storage_sync_parents(parent, existing);
    file_t *stage = ok ? file_create_temp_directory(parent) : NULL;
    string_t *temporary = stage ? fmt_string("{directory}/record", FMT(directory, file_path(stage))) : NULL;
    file_t *output = temporary ? file_new(temporary) : NULL, *destination = file_new(path);
    ok = stage && output && destination && storage_open_private(output);
    size_t written = 0;
    while (ok && written < string_byte_length(text)) {
        size_t count = 0;
        ok = file_write(output, string_c_str(text) + written, string_byte_length(text) - written, &count) && count > 0;
        written += count;
    }
    ok = ok && file_sync(output, false);
    if (output)
        ok = file_close(output) && ok;
    if (ok)
        ok = file_move(output, destination, true);
    if (output && !ok)
        file_delete(output);
    if (stage)
        file_remove_directory(stage);
    if (ok)
        ok = storage_sync_directory(directory);
    file_free(destination);
    file_free(output);
    string_free(temporary);
    file_free(stage);
    file_free(directory);
    string_free(parent);
    return ok;
}
