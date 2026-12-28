/**
 * @file numf_normal_mills.c
 * @brief Native generated Gaussian Mills-ratio Taylor rows with bounded fixed-grid evaluation.
 *
 * M(x)=Q(x)/phi(x) satisfies M'=x*M-1. Enclosed native real work generates each integer anchor,
 * and the differential recurrence supplies its coefficients without numerical reference engines.
 * The Laplace integral gives |c_n(a)|<=a^(-n-1), so 32 terms enclose half-unit neighbourhoods
 * around centres 8..16. Immutable rows are directly indexed and installed atomically. Only final
 * bounded work owners escape; no public numerical intermediate or source mutation is used.
 * Cached owners remain valid for normal consumers and are released during final module shutdown.
 */
#include <errno.h>
#include <float.h>
#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

#include "number-t.h"
#define MARS_NUMBER_INTEGER_INTERNAL_ACCESS
#include "number_integer.h"
#define MARS_NUMBER_NUMERIC_INTERNAL_ACCESS
#include "number_numeric.h"
#define MARS_NUMF_MATHS_INTERNAL_ACCESS
#include "numf_maths.h"

typedef struct {
    unsigned __int128 coefficient[33];
} mills_row_t;

static mills_row_t *mills_rows[17];

/* Published fixed-radix rows have no subordinate owners and live until final module teardown. */
static void __attribute__((destructor(101))) shutdown_rows(void)
{
    for (size_t i = 0; i < sizeof mills_rows / sizeof *mills_rows; ++i) {
        free(mills_rows[i]);
        mills_rows[i] = NULL;
    }
}

static __int128 larger(__int128 a, __int128 b)
{
    return a > b ? a : b;
}

static unsigned __int128 product(unsigned __int128 a, unsigned __int128 b)
{
    const uint64_t left[2] = {(uint64_t)a, (uint64_t)(a >> 64)};
    const uint64_t right[2] = {(uint64_t)b, (uint64_t)(b >> 64)};
    uint64_t digits[4];
    num_integer_multiply_pair_span(digits, left, right);
    return numf_series_pair_floor(digits, 124);
}

static bool generate_row(unsigned centre, mills_row_t *row)
{
    const size_t working = 640 + centre * centre;
    const numf_t *root_half = numf_constant_borrow(NUMF_CONST_SQRT_HALF, working + 32);
    numf_t *values[6] = {numf_small(centre, working)}, *density = NULL;
    numf_t *previous = NULL, *current = NULL, *next = NULL;
    bool ok = false;
    values[1] = values[0] && root_half ? numf_binary(values[0], root_half, NUMF_MULTIPLY, working) : NULL;
    __int128 complement_error;
    values[2] = values[1] ? numf_error_work(values[1], true, working, 512, &complement_error) : NULL;
    if (!values[2] || !numf_replace(values + 2, numf_take_scaled(values + 2, -1, false)))
        goto finish;
    --complement_error;
    int status = numf_normal_enclosed(values[0], 0, working, 512, &density);
    if (status <= 0) {
        if (!status)
            errno = ERANGE;
        goto finish;
    }
    current = numf_binary(values[2], density, NUMF_DIVIDE, working);
    if (!current)
        goto finish;
    __int128 error = larger(complement_error - numf_top(density) + 3, numf_top(current) - 512 + 3);
    error = larger(error, numf_top(current) - working + 2) + 1;
    unsigned growth = 32u - (unsigned)__builtin_clz(centre);
    /* Ignoring each positive integer division gives a deliberately coarse error growth.
     * Including every recurrence rounding still leaves every coefficient error below one grid unit. */
    if (error + 32 * (growth + 1) + 3 >= -126) {
        errno = ERANGE;
        goto finish;
    }
    for (unsigned n = 0; n <= 32; ++n) {
        numf_view_t coefficient;
        uint64_t digits[2];
        if (!numf_borrow(current, &coefficient) || !coefficient.count ||
            coefficient.negative != (bool)(n & 1) || !numf_series_import_pair124(digits, &coefficient)) {
            errno = ERANGE;
            goto finish;
        }
        row->coefficient[n] = (unsigned __int128)digits[1] << 64 | digits[0];
        if (n == 32)
            break;
        values[3] = numf_with_long(current, centre, NUMF_MULTIPLY, working);
        if (!values[3])
            goto finish;
        next = n ? numf_binary(values[3], previous, NUMF_ADD, working) :
                   numf_with_long(values[3], 1, NUMF_SUBTRACT, working);
        numf_free(values[3]);
        values[3] = NULL;
        if (!next || (n && !numf_replace(&next, numf_with_long(next, n + 1, NUMF_DIVIDE, working))))
            goto finish;
        numf_free(previous);
        previous = current;
        current = next;
        next = NULL;
    }
    ok = true;
finish:
    numf_free(next);
    numf_free(current);
    numf_free(previous);
    numf_free(density);
    numf_clear(values, 6);
    return ok;
}

static const mills_row_t *borrow_row(unsigned centre)
{
    mills_row_t *cached = __atomic_load_n(mills_rows + centre, __ATOMIC_ACQUIRE);
    if (cached)
        return cached;
    mills_row_t *created = malloc(sizeof(*created));
    if (!created)
        return NULL;
    if (!generate_row(centre, created)) {
        free(created);
        return NULL;
    }
    if (__atomic_compare_exchange_n(mills_rows + centre, &cached, created, false,
                                      __ATOMIC_ACQ_REL, __ATOMIC_ACQUIRE))
        return created;
    free(created);
    return cached;
}

/* A bounded Taylor row retains every original source bit before its final fixed-grid rounding. */
int numf_normal_mills_pair(const numf_t *source, numf_t **result)
{
    numf_view_t input;
    if (!numf_borrow(source, &input))
        return -1;
    if (!input.count || input.negative || input.count > 4 || numf_top(source) < 3 || numf_top(source) > 5)
        return 0;
    long double point = input.words[input.count - 1];
    if (input.count > 1)
        point += ldexpl((long double)input.words[input.count - 2], -64);
    point = ldexpl(point, (int)(input.scale + 64 * (input.count - 1)));
    unsigned centre = (unsigned)(point + .5L);
    if (centre == 17 && point <= 16.5L)
        centre = 16;
    if (centre < 8 || centre > 16)
        return 0;
    numf_t *anchor = numf_small(centre, 160);
    numf_t *delta = anchor ? numf_binary(source, anchor, NUMF_SUBTRACT, 160) : NULL;
    numf_free(anchor);
    if (!delta)
        return -1;
    numf_view_t displacement;
    uint64_t digits[2];
    int status = -1;
    if (!numf_borrow(delta, &displacement))
        goto finish;
    bool half = displacement.count == 1 && displacement.words[0] == 1 && displacement.scale == -1;
    if (numf_top(delta) > -1 && !half) {
        status = 0;
        goto finish;
    }
    if (!numf_series_import_pair124(digits, &displacement))
        goto finish;
    const mills_row_t *row = borrow_row(centre);
    if (!row)
        goto finish;
    unsigned __int128 argument = (unsigned __int128)digits[1] << 64 | digits[0];
    unsigned __int128 value = row->coefficient[32];
    if (!argument)
        value = row->coefficient[0];
    else {
        for (unsigned n = 32; n;) {
            unsigned __int128 term = product(value, argument), coefficient = row->coefficient[--n];
            if (!displacement.negative && term > coefficient) {
                status = 0;
                goto finish;
            }
            value = displacement.negative ? coefficient + term : coefficient - term;
        }
    }
    digits[0] = value;
    digits[1] = value >> 64;
    *result = numf_from_words(digits, digits[1] ? 2 : 1, -124, false, 192);
    status = *result ? 1 : -1;
finish:
    numf_free(delta);
    return status;
}
