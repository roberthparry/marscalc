/**
 * @file numq.c
 * @brief Canonical exact rational ownership built on the independent integer backend.
 *
 * One persistent allocation holds the normalised numerator and positive denominator.
 * Coprime inputs are copied directly; reduction reuses existing integer GCD and checked
 * exact division. Zero has the unique representation 0/1. Cloning and inversion preserve
 * canonical form without repeating reduction. Public rational dispatch consumes these
 * private owners while keeping integer payload layouts and their ABI unchanged.
 * Persistent owners share Number's bounded raw-storage recycler; temporary products and returned
 * C strings retain their separate ordinary allocation contracts.
 */
#include <errno.h>
#include <stdlib.h>
#include <string.h>

#include "number-t.h"
#define MARS_NUMBER_DISPATCH_INTERNAL_ACCESS
#include "number_dispatch.h"
#define MARS_NUMBER_CONSTANTS_INTERNAL_ACCESS
#include "number_constants.h"
#define MARS_NUMBER_INTEGER_INTERNAL_ACCESS
#include "number_integer.h"
#define MARS_NUMBER_RATIONAL_INTERNAL_ACCESS
#include "number_rational.h"
#define MARS_NUMBER_SCOPE_INTERNAL_ACCESS
#include "number_scope.h"
#define MARS_NUMQ_ARITHMETIC_INTERNAL_ACCESS
#include "numq_arithmetic.h"

struct _numq_t {
    size_t numerator_count;
    size_t denominator_count;
    bool negative;
    uint64_t digits[];
};

/* Reduced exact definitions are stored as integer bits, without parsing decimal text at runtime. */
static const numq_t constant_half = {
    .numerator_count = 1, .denominator_count = 1,
    .digits = {UINT64_C(0x1), UINT64_C(0x2)}
};
const number_t NUM_HALF = {{(uintptr_t)&constant_half, NUM_CONST_HALF,
    (uintptr_t)&number_numq_backend}};

static const numq_t constant_one_and_half = {
    .numerator_count = 1, .denominator_count = 1,
    .digits = {UINT64_C(0x3), UINT64_C(0x2)}
};
const number_t NUM_ONE_AND_HALF = {{(uintptr_t)&constant_one_and_half, NUM_CONST_ONE_AND_HALF,
    (uintptr_t)&number_numq_backend}};

static const numq_t constant_one_third = {
    .numerator_count = 1, .denominator_count = 1,
    .digits = {UINT64_C(0x1), UINT64_C(0x3)}
};
const number_t NUM_ONE_THIRD = {{(uintptr_t)&constant_one_third, NUM_CONST_ONE_THIRD,
    (uintptr_t)&number_numq_backend}};

static const numq_t constant_quarter = {
    .numerator_count = 1, .denominator_count = 1,
    .digits = {UINT64_C(0x1), UINT64_C(0x4)}
};
const number_t NUM_QUARTER = {{(uintptr_t)&constant_quarter, NUM_CONST_QUARTER,
    (uintptr_t)&number_numq_backend}};

static const numq_t constant_one_sixth = {
    .numerator_count = 1, .denominator_count = 1,
    .digits = {UINT64_C(0x1), UINT64_C(0x6)}
};
const number_t NUM_ONE_SIXTH = {{(uintptr_t)&constant_one_sixth, NUM_CONST_ONE_SIXTH,
    (uintptr_t)&number_numq_backend}};

static const numq_t constant_one_eighth = {
    .numerator_count = 1, .denominator_count = 1,
    .digits = {UINT64_C(0x1), UINT64_C(0x8)}
};
const number_t NUM_ONE_EIGHTH = {{(uintptr_t)&constant_one_eighth, NUM_CONST_ONE_EIGHTH,
    (uintptr_t)&number_numq_backend}};

static const numq_t constant_one_tenth = {
    .numerator_count = 1, .denominator_count = 1,
    .digits = {UINT64_C(0x1), UINT64_C(0xa)}
};
const number_t NUM_ONE_TENTH = {{(uintptr_t)&constant_one_tenth, NUM_CONST_ONE_TENTH,
    (uintptr_t)&number_numq_backend}};


static const numq_t constant_elementary_charge = {
    .numerator_count = 1, .denominator_count = 2,
    .digits = {UINT64_C(0x2fbfa33d), UINT64_C(0x1f12813088000000), UINT64_C(0x1027e72f)}
};
const number_t NUM_ELEMENTARY_CHARGE = {{(uintptr_t)&constant_elementary_charge, NUM_CONST_ELEMENTARY_CHARGE,
    (uintptr_t)&number_numq_backend}};

static const numq_t constant_planck = {
    .numerator_count = 1, .denominator_count = 3,
    .digits = {UINT64_C(0x7e61dbb), UINT64_C(0x872b940000000000), UINT64_C(0xbf46e3433cdef96a), UINT64_C(0x24b)}
};
const number_t NUM_PLANCK = {{(uintptr_t)&constant_planck, NUM_CONST_PLANCK,
    (uintptr_t)&number_numq_backend}};

static const numq_t constant_boltzmann = {
    .numerator_count = 1, .denominator_count = 2,
    .digits = {UINT64_C(0x151129), UINT64_C(0x6d7217caa0000000), UINT64_C(0x1431e0fae)}
};
const number_t NUM_BOLTZMANN = {{(uintptr_t)&constant_boltzmann, NUM_CONST_BOLTZMANN,
    (uintptr_t)&number_numq_backend}};


static const numq_t constant_standard_gravity = {
    .numerator_count = 1, .denominator_count = 1,
    .digits = {UINT64_C(0x2fe25), UINT64_C(0x4e20)}
};
const number_t NUM_STANDARD_GRAVITY = {{(uintptr_t)&constant_standard_gravity, NUM_CONST_STANDARD_GRAVITY,
    (uintptr_t)&number_numq_backend}};





typedef struct {
    uint64_t numerator;
    uint64_t denominator;
    bool negative;
} small_ratio_t;

static bool small_parts(number_t value, small_ratio_t *parts)
{
    const number_backend_t *backend = num_backend_of(&value);
    if (!backend)
        return false;
    if (backend->kind == NUMBER_RATIONAL) {
        const numq_t *rational = num_payload(&value);
        if (rational->numerator_count != 1 || rational->denominator_count != 1)
            return false;
        *parts = (small_ratio_t){rational->digits[0], rational->digits[1], rational->negative};
        return true;
    }
    number_integer_view_t view;
    if (!num_integer_borrow(&value, &view) || view.count > 1)
        return false;
    *parts = (small_ratio_t){view.count ? view.words[0] : 0, 1, view.negative};
    return true;
}

static numq_t *capture(const uint64_t *numerator, size_t numerator_count,
                       const uint64_t *denominator, size_t denominator_count, bool negative);

/* Capture the native kernel's proved reduced products through ordinary private ownership. */
numq_t *numq_capture_pair(unsigned __int128 numerator, unsigned __int128 denominator, bool negative)
{
    uint64_t n[] = {(uint64_t)numerator, numerator >> 64}, d[] = {(uint64_t)denominator, denominator >> 64};
    if (!numerator) {
        d[0] = 1;
        d[1] = 0;
    }
    return capture(n, !numerator ? 0 : n[1] ? 2 : 1, d, d[1] ? 2 : 1, negative);
}

static numq_t *small_result(unsigned __int128 numerator, unsigned __int128 denominator, bool negative)
{
    if (!numerator)
        return numq_capture_pair(0, 1, false);
    if (((numerator | denominator) >> 64) == 0) {
        uint64_t common = num_integer_gcd_word(numerator, denominator);
        return numq_capture_pair((uint64_t)numerator / common, (uint64_t)denominator / common, negative);
    }
    unsigned __int128 common = num_integer_gcd_pair(numerator, denominator);
    if (common != 1) {
        numerator /= common;
        denominator /= common;
    }
    return numq_capture_pair(numerator, denominator, negative);
}

/* Fuse proved short component products before canonical reduction, without allocating intermediate owners. */
numq_t *numq_add_short(number_t left, number_t right, bool subtract, bool *matched)
{
    small_ratio_t a, b;
    *matched = small_parts(left, &a) && small_parts(right, &b);
    if (!*matched)
        return NULL;
    uint64_t common = num_integer_gcd_word(a.denominator, b.denominator);
    unsigned __int128 x = (unsigned __int128)a.numerator * (b.denominator / common);
    unsigned __int128 y = (unsigned __int128)b.numerator * (a.denominator / common), numerator;
    bool negative = a.negative, carry = false;
    if (a.negative == (b.negative != subtract)) {
        carry = __builtin_add_overflow(x, y, &numerator);
    } else if (x >= y) {
        numerator = x - y;
    } else {
        numerator = y - x;
        negative = !negative;
    }
    if (carry) {
        /* A 129-bit sum requires common == 1: each product is strictly below 2^128/common.
         * Coprime denominators then prove that no final cancellation is needed. */
        uint64_t n[] = {(uint64_t)numerator, numerator >> 64, 1};
        unsigned __int128 product = (unsigned __int128)a.denominator * b.denominator;
        uint64_t d[] = {(uint64_t)product, product >> 64};
        return capture(n, 3, d, d[1] ? 2 : 1, negative);
    }
    if (!numerator)
        return numq_capture_pair(0, 1, false);
    uint64_t reduce = common == 1 ? 1 : num_integer_gcd_word(numerator % common, common);
    if (reduce != 1)
        numerator /= reduce;
    unsigned __int128 denominator = (unsigned __int128)(a.denominator / common) * (b.denominator / reduce);
    return numq_capture_pair(numerator, denominator, negative);
}

/* Short multiplication and division retain exact products and defer one final GCD to the shared constructor. */
numq_t *numq_mul_short(number_t left, number_t right, bool divide, bool *matched)
{
    small_ratio_t a, b;
    *matched = small_parts(left, &a) && small_parts(right, &b);
    if (!*matched)
        return NULL;
    if (divide) {
        if (!b.numerator) {
            errno = EDOM;
            return NULL;
        }
        uint64_t swap = b.numerator;
        b.numerator = b.denominator;
        b.denominator = swap;
    }
    /* Canonical equal magnitudes square without introducing any common factor. */
    if (a.numerator == b.numerator && a.denominator == b.denominator)
        return numq_capture_pair((unsigned __int128)a.numerator * b.numerator,
                                 (unsigned __int128)a.denominator * b.denominator, a.negative != b.negative);
    if (((a.numerator | b.numerator | a.denominator | b.denominator) >> 32) == 0)
        return small_result((unsigned __int128)a.numerator * b.numerator,
                            (unsigned __int128)a.denominator * b.denominator, a.negative != b.negative);
    return numq_multiply_words(a.numerator, a.denominator, b.numerator, b.denominator, a.negative != b.negative);
}

static numq_t *allocate_parts(size_t numerator_count, size_t denominator_count)
{
    size_t limit = (SIZE_MAX - sizeof(numq_t)) / sizeof(uint64_t);
    if (denominator_count > limit || numerator_count > limit - denominator_count) {
        errno = EOVERFLOW;
        return NULL;
    }
    return num_owned_allocate(sizeof(numq_t) + (numerator_count + denominator_count) * sizeof(uint64_t));
}

static numq_t *capture(const uint64_t *numerator, size_t numerator_count,
                       const uint64_t *denominator, size_t denominator_count, bool negative)
{
    numq_t *result = allocate_parts(numerator_count, denominator_count);
    if (!result)
        return NULL;
    *result = (numq_t){.numerator_count = numerator_count, .denominator_count = denominator_count,
                       .negative = numerator_count && negative};
    if (numerator_count)
        memcpy(result->digits, numerator, numerator_count * sizeof(uint64_t));
    memcpy(result->digits + numerator_count, denominator, denominator_count * sizeof(uint64_t));
    return result;
}

static bool valid_product_views(const number_integer_view_t *views)
{
    if (!views) {
        errno = EINVAL;
        return false;
    }
    for (size_t i = 0; i < 4; ++i) {
        if (views[i].count && !views[i].words) {
            errno = EINVAL;
            return false;
        }
    }
    if (!views[1].count || !views[3].count) {
        errno = EDOM;
        return false;
    }
    return true;
}

static numq_t *capture_product_views(const number_integer_view_t views[4])
{
    if (!views[0].count || !views[2].count)
        return numq_capture_pair(0, 1, false);
    size_t n = views[0].count + views[2].count, d = views[1].count + views[3].count;
    if (n < views[0].count || d < views[1].count) {
        errno = EOVERFLOW;
        return NULL;
    }
    numq_t *result = allocate_parts(n, d);
    if (!result)
        return NULL;
    n = num_integer_product_span(result->digits, views[0].words, views[0].count, views[2].words, views[2].count);
    d = n != SIZE_MAX ? num_integer_product_span(result->digits + n, views[1].words, views[1].count,
                                                views[3].words, views[3].count) : SIZE_MAX;
    if (n == SIZE_MAX || d == SIZE_MAX) {
        num_owned_release(result);
        return NULL;
    }
    *result = (numq_t){.numerator_count = n, .denominator_count = d,
                       .negative = views[0].negative ^ views[1].negative ^ views[2].negative ^ views[3].negative};
    return result;
}

/* Multiply already reduced factors directly into one final rational owner. */
numq_t *numq_capture_products(const number_integer_view_t *parts)
{
    return valid_product_views(parts) ? capture_product_views(parts) : NULL;
}

/* Canonical squared parts stay coprime; the same product allocation handles arbitrary source widths. */
numq_t *numq_square(const numq_t *value)
{
    if (!value) {
        errno = EINVAL;
        return NULL;
    }
    number_integer_view_t parts[4] = {
        {.words = value->digits, .count = value->numerator_count},
        {.words = value->digits + value->numerator_count, .count = value->denominator_count}
    };
    parts[2] = parts[0];
    parts[3] = parts[1];
    return capture_product_views(parts);
}

/* Cross-cancel word factors in borrowed scratch without creating intermediate owners. */
numq_t *numq_capture_word_products(const number_integer_view_t *parts, uint64_t first, uint64_t second)
{
    number_integer_view_t views[4];
    if (!parts || !first || !second) {
        errno = EINVAL;
        return NULL;
    }
    if (!valid_product_views(parts))
        return NULL;
    memcpy(views, parts, sizeof(views));
    const uint64_t divisors[4] = {first, second, second, first};
    size_t total = 0;
    for (size_t i = 0; i < 4; ++i) {
        if (divisors[i] == 1)
            continue;
        if (views[i].count > SIZE_MAX / sizeof(uint64_t) - total) {
            errno = EOVERFLOW;
            return NULL;
        }
        total += views[i].count;
    }
    uint64_t local[128], *work = total > 128 ? malloc(total * sizeof(uint64_t)) : local;
    if (!work)
        return NULL;
    uint64_t *next = work;
    numq_t *result = NULL;
    for (size_t i = 0; i < 4; ++i) {
        if (divisors[i] == 1)
            continue;
        size_t count = num_integer_divide_word(next, views + i, divisors[i]);
        if (count == SIZE_MAX)
            goto finish;
        size_t capacity = views[i].count;
        views[i].words = next;
        views[i].count = count;
        next += capacity;
    }
    result = capture_product_views(views);
finish:
    if (work != local)
        free(work);
    return result;
}

/* Coprime denominators prove reduction before any result digits are allocated. */
numq_t *numq_capture_coprime_sum(const number_integer_view_t *views, bool subtract)
{
    if (!valid_product_views(views))
        return NULL;
    size_t x = views[0].count + views[3].count, y = views[2].count + views[1].count;
    size_t d = views[1].count + views[3].count, n = (x > y ? x : y) + 1;
    if (x < views[0].count || y < views[2].count || d < views[1].count || !n ||
        x > SIZE_MAX / sizeof(uint64_t) || y > SIZE_MAX / sizeof(uint64_t) - x) {
        errno = EOVERFLOW;
        return NULL;
    }
    numq_t *result = allocate_parts(n, d);
    if (!result)
        return NULL;
    uint64_t local[64], *work = x + y > 64 ? malloc((x + y) * sizeof(uint64_t)) : local;
    if (!work) {
        num_owned_release(result);
        return NULL;
    }
    size_t xc = num_integer_product_words(work, views, views + 3);
    size_t yc = num_integer_product_words(work + x, views + 2, views + 1);
    bool negative = false;
    if (xc != SIZE_MAX && yc != SIZE_MAX) {
        number_integer_view_t left = {.words = work, .count = xc, .negative = views[0].negative};
        number_integer_view_t right = {.words = work + x, .count = yc, .negative = views[2].negative};
        n = num_integer_sum_words(result->digits, &left, &right, subtract, &negative);
        d = n != SIZE_MAX ? num_integer_product_words(result->digits + n, views + 1, views + 3) : SIZE_MAX;
    } else {
        n = SIZE_MAX;
    }
    if (work != local)
        free(work);
    if (n == SIZE_MAX || d == SIZE_MAX || !n) {
        num_owned_release(result);
        return n == 0 ? numq_capture_pair(0, 1, false) : NULL;
    }
    *result = (numq_t){.numerator_count = n, .denominator_count = d, .negative = negative};
    return result;
}

/* Retain intermediate digits in one bounded workspace when the denominator GCD fits a word. */
numq_t *numq_capture_word_sum(const number_integer_view_t *views, uint64_t common, bool subtract)
{
    if (common <= 1) {
        errno = EINVAL;
        return NULL;
    }
    if (!valid_product_views(views))
        return NULL;
    size_t x = views[0].count + views[3].count, y = views[2].count + views[1].count;
    size_t n = (x > y ? x : y) + 1;
    if (x < views[0].count || y < views[2].count || !n) {
        errno = EOVERFLOW;
        return NULL;
    }
    const size_t spans[] = {views[1].count, views[3].count, x, y, n, n, views[3].count};
    size_t total = 0;
    for (size_t i = 0; i < sizeof(spans) / sizeof(*spans); ++i) {
        if (spans[i] > SIZE_MAX / sizeof(uint64_t) - total) {
            errno = EOVERFLOW;
            return NULL;
        }
        total += spans[i];
    }
    uint64_t local[256], *work = total > 256 ? malloc(total * sizeof(uint64_t)) : local;
    if (!work)
        return NULL;
    uint64_t *da = work, *db = da + spans[0], *a = db + spans[1], *b = a + x;
    uint64_t *sum = b + y, *reduced_sum = sum + n, *reduced_d = reduced_sum + n;
    numq_t *result = NULL;
    size_t ac = num_integer_divide_word(da, views + 1, common);
    size_t bc = num_integer_divide_word(db, views + 3, common);
    if (ac == SIZE_MAX || bc == SIZE_MAX)
        goto finish;
    number_integer_view_t dleft = {.words = da, .count = ac}, dright = {.words = db, .count = bc};
    size_t xc = num_integer_product_words(a, views, &dright);
    size_t yc = num_integer_product_words(b, views + 2, &dleft);
    if (xc == SIZE_MAX || yc == SIZE_MAX)
        goto finish;
    number_integer_view_t left = {.words = a, .count = xc, .negative = views[0].negative};
    number_integer_view_t right = {.words = b, .count = yc, .negative = views[2].negative};
    bool negative;
    n = num_integer_sum_words(sum, &left, &right, subtract, &negative);
    if (n == SIZE_MAX)
        goto finish;
    if (!n) {
        result = numq_capture_pair(0, 1, false);
        goto finish;
    }
    uint64_t reduce = num_integer_gcd_span_word(sum, n, common);
    if (!reduce)
        goto finish;
    number_integer_view_t numerator = {.words = sum, .count = n};
    number_integer_view_t denominator = {.words = views[3].words, .count = views[3].count};
    if (reduce != 1) {
        size_t nc = num_integer_divide_word(reduced_sum, &numerator, reduce);
        size_t dc = num_integer_divide_word(reduced_d, &denominator, reduce);
        if (nc == SIZE_MAX || dc == SIZE_MAX)
            goto finish;
        numerator.words = reduced_sum;
        numerator.count = nc;
        denominator.words = reduced_d;
        denominator.count = dc;
    }
    result = allocate_parts(numerator.count, dleft.count + denominator.count);
    if (!result)
        goto finish;
    memcpy(result->digits, numerator.words, numerator.count * sizeof(uint64_t));
    size_t dc = num_integer_product_words(result->digits + numerator.count, &dleft, &denominator);
    if (dc == SIZE_MAX) {
        num_owned_release(result);
        result = NULL;
        goto finish;
    }
    *result = (numq_t){.numerator_count = numerator.count, .denominator_count = dc, .negative = negative};
finish:
    if (work != local)
        free(work);
    return result;
}

/* Reuse the first remainder for reduction; exact quotients never acquire a disposable fraction owner. */
number_t numq_divide_integer_short(const number_t *numerator, const number_t *denominator)
{
    number_integer_view_t n, d;
    if (!num_integer_borrow_pair(numerator, denominator, &n, &d)) {
        errno = EINVAL;
        return (number_t){0};
    }
    if (n.count <= 2 || !d.count || d.count > 2)
        return num_rational_publish(numq_create(*numerator, *denominator));
    if (n.count > SIZE_MAX / sizeof(uint64_t)) { errno = EOVERFLOW; return (number_t){0}; }
    uint64_t local[192], *work = n.count <= 192 ? local : malloc(n.count * sizeof *work);
    if (!work) return (number_t){0};
    uint64_t remainder[2] = {0};
    unsigned __int128 divisor = d.words[0];
    size_t count;
    if (d.count == 1) {
        remainder[0] = num_integer_divide_word_span(work, n.words, n.count, d.words[0]);
        count = n.count;
        while (count && !work[count - 1]) --count;
    } else {
        divisor |= (unsigned __int128)d.words[1] << 64;
        count = num_integer_divide_pair_words(work, remainder, n.words, n.count, divisor);
    }
    bool negative = n.negative != d.negative;
    number_t result;
    if (!(remainder[0] | remainder[1])) {
        result = num_integer_from_words(work, count, negative);
    } else {
        unsigned __int128 rest = remainder[0] | (unsigned __int128)remainder[1] << 64;
        unsigned __int128 common = d.count == 1 ? num_integer_gcd_word((uint64_t)rest, (uint64_t)divisor) :
            num_integer_gcd_pair(rest, divisor);
        if (common == 1) {
            result = num_rational_publish(capture(n.words, n.count, d.words, d.count, negative));
        } else {
            if (!(common >> 64)) {
                (void)num_integer_divide_word_span(work, n.words, n.count, (uint64_t)common);
                count = n.count;
                while (count && !work[count - 1]) --count;
            } else {
                count = num_integer_divide_pair_words(work, remainder, n.words, n.count, common);
            }
            divisor /= common;
            uint64_t reduced[] = {(uint64_t)divisor, (uint64_t)(divisor >> 64)};
            result = num_rational_publish(capture(work, count, reduced, reduced[1] ? 2 : 1, negative));
        }
    }
    if (work != local) free(work);
    return result;
}

/* Preserve borrowed inputs while capturing a unique reduced rational owner. */
numq_t *numq_create(number_t numerator, number_t denominator)
{
    number_integer_view_t n, d;
    if (!num_integer_borrow_pair(&numerator, &denominator, &n, &d)) {
        errno = EINVAL;
        return NULL;
    }
    if (!d.count) {
        errno = EDOM;
        return NULL;
    }
    if (!n.count) {
        const uint64_t one = 1;
        return capture(NULL, 0, &one, 1, false);
    }
    if (n.count <= 2 && d.count <= 2) {
        unsigned __int128 numerator_value = n.words[0], denominator_value = d.words[0];
        if (n.count == 2)
            numerator_value |= (unsigned __int128)n.words[1] << 64;
        if (d.count == 2)
            denominator_value |= (unsigned __int128)d.words[1] << 64;
        return small_result(numerator_value, denominator_value, n.negative != d.negative);
    }
    number_t common = num_gcd(numerator, denominator);
    if (!num_is_valid(common))
        return NULL;
    number_integer_view_t g;
    if (!num_integer_borrow(&common, &g)) {
        num_destroy(&common);
        errno = EINVAL;
        return NULL;
    }
    numq_t *result = NULL;
    if (g.count == 1 && g.words[0] == 1) {
        result = capture(n.words, n.count, d.words, d.count, n.negative != d.negative);
    } else if (n.count == 1 && d.count == 1 && ((n.words[0] | d.words[0]) >> 32) == 0) {
        /* The divisor is bounded by both inputs; use their proved native width
         * without constructing two temporary quotient owners. */
        uint32_t divisor = (uint32_t)g.words[0];
        uint64_t reduced_n = (uint32_t)n.words[0] / divisor, reduced_d = (uint32_t)d.words[0] / divisor;
        result = capture(&reduced_n, 1, &reduced_d, 1, n.negative != d.negative);
    } else {
        number_t reduced_n = num_divexact(numerator, common);
        number_t reduced_d = num_is_valid(reduced_n) ? num_divexact(denominator, common) : (number_t){0};
        if (num_integer_borrow_pair(&reduced_n, &reduced_d, &n, &d))
            result = capture(n.words, n.count, d.words, d.count, n.negative != d.negative);
        num_destroy(&reduced_d);
        num_destroy(&reduced_n);
    }
    num_destroy(&common);
    return result;
}

/* Copy the entire canonical owner without acquiring separate integer allocations. */
numq_t *numq_clone(const numq_t *value)
{
    if (!value) {
        errno = EINVAL;
        return NULL;
    }
    size_t bytes = sizeof(*value) + (value->numerator_count + value->denominator_count) * sizeof(uint64_t);
    numq_t *copy = num_owned_allocate(bytes);
    if (copy)
        memcpy(copy, value, bytes);
    return copy;
}

/* Retain canonical magnitudes while replacing only the numerator sign. */
numq_t *numq_copy_sign(const numq_t *value, bool negative)
{
    numq_t *copy = numq_clone(value);
    if (copy)
        copy->negative = copy->numerator_count && negative;
    return copy;
}

/* Arithmetic callers prove reduction before capturing the independent final owner. */
numq_t *numq_capture_canonical(number_t numerator, number_t denominator)
{
    number_integer_view_t n, d;
    if (!num_integer_borrow_pair(&numerator, &denominator, &n, &d)) {
        errno = EINVAL;
        return NULL;
    }
    if (!d.count) {
        errno = EDOM;
        return NULL;
    }
    if (!n.count) {
        const uint64_t one = 1;
        return capture(NULL, 0, &one, 1, false);
    }
    return capture(n.words, n.count, d.words, d.count, n.negative != d.negative);
}

/* All persistent digits belong to this one allocation. */
void numq_free(numq_t *value)
{
    num_owned_release(value);
}

/* Query compaction without materialising a full borrowed component view. */
bool numq_is_integer(const numq_t *value)
{
    return value && value->denominator_count == 1 && value->digits[value->numerator_count] == 1;
}

/* Expose only immutable canonical digits, never writable storage or an owner layout. */
bool numq_borrow(const numq_t *value, numq_view_t *view)
{
    if (!view)
        return false;
    *view = (numq_view_t){0};
    if (!value)
        return false;
    *view = (numq_view_t){value->numerator_count ? value->digits : NULL, value->numerator_count,
                          value->digits + value->numerator_count, value->denominator_count, value->negative};
    return true;
}

/* Canonical zero has no numerator digits or sign. */
int numq_sign(const numq_t *value)
{
    return value && value->numerator_count ? (value->negative ? -1 : 1) : 0;
}

/* Swapping reduced magnitudes preserves coprimality, with the sign on the numerator. */
numq_t *numq_reciprocal(const numq_t *value)
{
    if (!value || !value->numerator_count) {
        errno = value ? EDOM : EINVAL;
        return NULL;
    }
    return capture(value->digits + value->numerator_count, value->denominator_count,
                   value->digits, value->numerator_count, value->negative);
}

/* Return independent integer ownership through the existing magnitude constructor. */
number_t numq_numerator(const numq_t *value)
{
    if (!value) {
        errno = EINVAL;
        return (number_t){0};
    }
    return num_integer_from_words(value->digits, value->numerator_count, value->negative);
}

/* Return the positive denominator without transferring any rational storage. */
number_t numq_denominator(const numq_t *value)
{
    if (!value) {
        errno = EINVAL;
        return (number_t){0};
    }
    return num_integer_from_words(value->digits + value->numerator_count, value->denominator_count, false);
}

/* Compose exact decimal coefficients without any floating conversion or reparsing. */
char *numq_to_c_string(const numq_t *value)
{
    if (!value) {
        errno = EINVAL;
        return NULL;
    }
    char *numerator = numz_decimal_text(value->digits, value->numerator_count, value->negative);
    if (!numerator || (value->denominator_count == 1 && value->digits[value->numerator_count] == 1))
        return numerator;
    char *denominator = numz_decimal_text(value->digits + value->numerator_count, value->denominator_count, false);
    if (!denominator) {
        free(numerator);
        return NULL;
    }
    size_t n = strlen(numerator), d = strlen(denominator);
    char *text = NULL;
    if (d <= SIZE_MAX - 2 && n <= SIZE_MAX - d - 2) {
        text = malloc(n + d + 2);
        if (text) {
            memcpy(text, numerator, n);
            text[n] = '/';
            memcpy(text + n + 1, denominator, d + 1);
        }
    } else {
        errno = EOVERFLOW;
    }
    free(numerator);
    free(denominator);
    return text;
}
