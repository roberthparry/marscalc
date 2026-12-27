/**
 * @file number_zeta_index.c
 * @brief Shared native disk probes and winding-based height ordering of zeta preimages.
 *
 * Euler--Maclaurin uses independently generated Bernoulli coefficients and scaled rising products.
 * Disk arithmetic propagates source and coefficient uncertainty; the periodic-Bernoulli integral
 * bounds the omitted tail. Conservative native elementary allowances remain experimental and are
 * checked independently before probes are used to accept an index. These probes locate roots and
 * never provide the digits of a public arbitrary-precision result.
 */
#include <complex.h>
#include <errno.h>
#include <float.h>
#include <math.h>
#include <pthread.h>
#include <stddef.h>
#include <stdlib.h>

#define MARS_SHARED_NUMBER_ZETA_INVERSE_INTERNAL_ACCESS
#include "number_zeta_inverse.h"

typedef struct {
    long double complex centre;
    long double radius;
} disk_t;

enum { COEFFICIENTS = 64, PROBE_LOGS = 577 };
static long double coefficients[COEFFICIENTS];
static long double integer_logs[PROBE_LOGS];
static unsigned integer_factors[PROBE_LOGS];
static bool coefficients_ready;
static pthread_mutex_t coefficient_lock = PTHREAD_MUTEX_INITIALIZER;
static pthread_mutex_t zero_lock = PTHREAD_MUTEX_INITIALIZER;
static number_zeta_box_t zero_boxes[512];
static bool zero_known[512];
static const long double allowance = 0x1p-46L;

/* The first sixteen Bernoulli fractions are exact integer data. Higher orders use the
 * absolutely convergent even-zeta formula; summing through eight leaves less than2^-96
 * relatively from order17. Native rounding is covered by the wider coefficient allowance. */
static bool prepare_coefficients(void)
{
    static const long double numerators[16] = {
        1, -1, 1, -1, 5, -691, 7, -3617, 43867, -174611, 854513, -236364091,
        8553103, -23749461029.0L, 8615841276005.0L, -7709321041217.0L
    };
    static const long double denominators[16] = {
        6, 30, 42, 30, 66, 2730, 6, 510, 798, 330, 138, 2730, 6, 870, 14322, 510
    };
    pthread_mutex_lock(&coefficient_lock);
    if (!coefficients_ready) {
        for (unsigned k = 1; k < PROBE_LOGS; ++k)
            integer_logs[k] = logl(k);
        for (unsigned prime = 2; prime < PROBE_LOGS; ++prime) {
            if (integer_factors[prime]) continue;
            integer_factors[prime] = prime;
            if (prime > (PROBE_LOGS - 1u) / prime) continue;
            for (unsigned composite = prime * prime; composite < PROBE_LOGS; composite += prime)
                if (!integer_factors[composite]) integer_factors[composite] = prime;
        }
        long double factorial = 1, inverse_square = 1 / (4 * acosl(-1.0L) * acosl(-1.0L));
        long double power = inverse_square;
        for (unsigned i = 1; i <= COEFFICIENTS; ++i) {
            factorial *= (2 * (long double)i - 1) * (2 * (long double)i);
            if (i <= 16)
                coefficients[i - 1] = numerators[i - 1] / denominators[i - 1] / factorial;
            else {
                long double zeta = 1;
                for (unsigned k = 2; k <= 8; ++k)
                    zeta += powl(k, -2 * (long double)i);
                coefficients[i - 1] = (i % 2 ? 2 : -2) * zeta * power;
            }
            power *= inverse_square;
        }
        coefficients_ready = true;
    }
    pthread_mutex_unlock(&coefficient_lock);
    return true;
}

static long double inflated(long double value)
{
    return (value + LDBL_MIN) * (1 + allowance);
}

static disk_t add(disk_t a, disk_t b)
{
    long double complex centre = a.centre + b.centre;
    return (disk_t){centre, inflated(a.radius + b.radius +
        allowance * (cabsl(a.centre) + cabsl(b.centre) + cabsl(centre)))};
}

static disk_t negate(disk_t a)
{
    return (disk_t){-a.centre, a.radius};
}

static disk_t product(disk_t a, disk_t b)
{
    long double aa = cabsl(a.centre), bb = cabsl(b.centre);
    return (disk_t){a.centre * b.centre, inflated(aa * b.radius + bb * a.radius +
        a.radius * b.radius + 4 * allowance * aa * bb)};
}

static disk_t scalar(long double value)
{
    return (disk_t){value, 0};
}

static disk_t scale(disk_t a, long double value)
{
    return product(a, scalar(value));
}

static disk_t exponential(disk_t a)
{
    long double complex centre = cexpl(a.centre);
    long double norm = cabsl(centre);
    return (disk_t){centre, inflated(norm * (expm1l(a.radius) + 8 * allowance))};
}

static long double magnitude(disk_t a)
{
    return inflated(cabsl(a.centre) + a.radius);
}

/* Multiplying the pole term analytically leaves N^(1-s), including at the removable point s=1. */
bool number_zeta_probe(const long double point[2], long double radius, const long double target[2],
                      long double target_radius, long double result[2], long double *error,
                      long double slope[2])
{
    if (!point || !target || !result || !error || radius < 0 || target_radius < 0 ||
        !isfinite(radius) || !isfinite(target_radius) || !isfinite(point[0]) || !isfinite(point[1]) ||
        !isfinite(target[0]) || !isfinite(target[1])) {
        errno = EINVAL;
        return false;
    }
    if (radius > 1 || point[0] < 0 || point[0] > 64 || fabsl(point[1]) > 1024) {
        result[0] = result[1] = 0;
        *error = INFINITY;
        return true;
    }
    if (!prepare_coefficients())
        return false;
    disk_t s = {CMPLXL(point[0], point[1]), radius};
    disk_t target_value = {CMPLXL(target[0], target[1]), target_radius};
    unsigned endpoint = 32 + (unsigned)ceill((fabsl(point[0]) + fabsl(point[1])) / 2);
    disk_t sum = scalar(0), derivative = scalar(0);
    disk_t powers[PROBE_LOGS];
    for (unsigned k = 1; k < endpoint; ++k) {
        long double logarithm = integer_logs[k];
        disk_t log_value = {logarithm, inflated(allowance * fabsl(logarithm))};
        unsigned prime = integer_factors[k];
        disk_t term = k == 1 ? scalar(1) : prime != k ? product(powers[prime], powers[k / prime]) :
            exponential(negate(product(s, log_value)));
        powers[k] = term;
        sum = add(sum, term);
        if (slope) derivative = add(derivative, negate(product(term, log_value)));
    }
    long double logarithm = integer_logs[endpoint];
    disk_t log_value = {logarithm, inflated(allowance * fabsl(logarithm))};
    disk_t power = exponential(negate(product(s, log_value)));
    sum = add(sum, scale(power, .5L));
    if (slope) derivative = add(derivative, scale(product(power, log_value), -.5L));
    disk_t rising = scalar(1), rising_derivative = scalar(0), term = scalar(0);
    long double tail = INFINITY;
    unsigned degree = 0;
    for (unsigned order = 1; order <= COEFFICIENTS; ++order) {
        while (degree < 2 * order - 1) {
            disk_t factor = scale(add(s, scalar(degree)), 1.0L / endpoint);
            if (slope)
                rising_derivative = add(product(rising_derivative, factor), scale(rising, 1.0L / endpoint));
            rising = product(rising, factor);
            ++degree;
        }
        disk_t coefficient = {coefficients[order - 1],
            inflated(16 * allowance * fabsl(coefficients[order - 1]))};
        disk_t common = product(power, coefficient);
        term = product(common, rising);
        sum = add(sum, term);
        if (slope) {
            disk_t term_derivative = product(common, add(rising_derivative, negate(product(rising, log_value))));
            derivative = add(derivative, term_derivative);
        }
        long double denominator = point[0] - radius + 2 * order - 1;
        long double last_factor = magnitude(add(s, scalar(2 * order - 1)));
        tail = denominator > 0 ? inflated(magnitude(term) * last_factor / denominator) : INFINITY;
        if (order >= 2 && tail < 0x1p-70L)
            break;
    }
    disk_t offset = add(s, scalar(-1)), difference = add(sum, negate(target_value));
    disk_t whole = add(product(offset, difference), scale(power, endpoint));
    whole.radius = inflated(whole.radius + magnitude(offset) * tail);
    result[0] = creall(whole.centre);
    result[1] = cimagl(whole.centre);
    *error = whole.radius;
    if (slope) {
        disk_t d = add(add(difference, product(offset, derivative)),
                       negate(scale(product(power, log_value), endpoint)));
        slope[0] = creall(d.centre);
        slope[1] = cimagl(d.centre);
    }
    return true;
}

typedef struct {
    long double point[2];
    long double value[2];
    long double error;
} observation_t;

typedef struct {
    long double target[2];
    long double target_error;
    size_t evaluations;
    bool fatal;
    bool real_target;
    number_zeta_checkpoint_t checkpoint;
    void *checkpoint_context;
    number_zeta_box_t roots[512];
    size_t count;
} search_t;

static bool observe(search_t *search, const long double point[2], long double radius,
                     observation_t *result)
{
    if (search->checkpoint && !search->checkpoint(search->checkpoint_context)) {
        search->fatal = true;
        if (!errno) errno = ECANCELED;
        return false;
    }
    if (++search->evaluations > 2000000) {
        errno = ERANGE;
        return false;
    }
    result->point[0] = point[0];
    result->point[1] = point[1];
    if (!number_zeta_probe(point, radius, search->target, search->target_error,
                          result->value, &result->error, NULL)) {
        search->fatal = true;
        return false;
    }
    return true;
}

/* The actual image and endpoint uncertainty remain in one convex disk avoiding zero, so their
 * endpoint chord has the same local winding. Native angle error is checked against an integer below. */
static bool edge(search_t *search, const observation_t *left, const observation_t *right,
                  unsigned depth, long double *angle)
{
    if (depth > 48 || hypotl(left->value[0], left->value[1]) <= left->error ||
        hypotl(right->value[0], right->value[1]) <= right->error) {
        errno = ERANGE;
        return false;
    }
    long double point[2] = {(left->point[0] + right->point[0]) / 2,
                            (left->point[1] + right->point[1]) / 2};
    long double radius = hypotl(left->point[0] - right->point[0], left->point[1] - right->point[1]) / 2;
    observation_t disk;
    if (!observe(search, point, radius, &disk))
        return false;
    long double enclosure = disk.error;
    enclosure = fmaxl(enclosure, hypotl(left->value[0] - disk.value[0],
                                        left->value[1] - disk.value[1]) + left->error);
    enclosure = fmaxl(enclosure, hypotl(right->value[0] - disk.value[0],
                                        right->value[1] - disk.value[1]) + right->error);
    if (isfinite(enclosure) && enclosure * (1 + 0x1p-40L) < hypotl(disk.value[0], disk.value[1])) {
        long double cross = left->value[0] * right->value[1] - left->value[1] * right->value[0];
        long double dot = left->value[0] * right->value[0] + left->value[1] * right->value[1];
        *angle += atan2l(cross, dot);
        return true;
    }
    observation_t middle;
    if (!observe(search, point, 0, &middle))
        return false;
    return edge(search, left, &middle, depth + 1, angle) &&
           edge(search, &middle, right, depth + 1, angle);
}

static int count(search_t *search, const number_zeta_box_t *box)
{
    const long double corners[4][2] = {{box->left, box->bottom}, {box->right, box->bottom},
                                      {box->right, box->top}, {box->left, box->top}};
    observation_t values[4];
    for (unsigned i = 0; i < 4; ++i)
        if (!observe(search, corners[i], 0, values + i))
            return -1;
    long double angle = 0;
    for (unsigned i = 0; i < 4; ++i)
        if (!edge(search, values + i, values + (i + 1) % 4, 0, &angle))
            return -1;
    long double winding = angle / (2 * acosl(-1.0L));
    long double nearest = roundl(winding);
    if (!isfinite(nearest) || nearest < 0 || nearest > 1024 || fabsl(winding - nearest) > 0x1p-16L) {
        errno = ERANGE;
        return -1;
    }
    return (int)nearest;
}

static bool isolate(search_t *search, const number_zeta_box_t *box, int roots, unsigned depth,
                      long double height_tolerance)
{
    if (!roots || box->top <= 0)
        return true;
    if (depth > 96 || search->count == sizeof(search->roots) / sizeof(*search->roots)) {
        errno = ERANGE;
        return false;
    }
    if (roots == 1 && search->real_target && box->bottom < 0 && box->top > 0) {
        long double half = fminl(-box->bottom, box->top) / 2;
        number_zeta_box_t symmetric = {box->left, box->right, -half, half};
        int real = count(search, &symmetric);
        if (real == 1)
            return true;
        if (search->fatal)
            return false;
    }
    long double width = box->right - box->left, height = box->top - box->bottom;
    /* This rectangle establishes order, not result digits. Precision-aware refinement follows
     * separately, so avoid repeatedly counting contours after disjoint heights are already available. */
    if (roots == 1 && box->bottom > 0 && width < .25L && height < height_tolerance) {
        search->roots[search->count++] = *box;
        return true;
    }
    bool horizontal = height > width || (roots == 1 && width < .25L);
    const long double fractions[] = {.5L, .375L, .625L, .25L, .75L};
    for (unsigned trial = 0; trial < sizeof(fractions) / sizeof(*fractions); ++trial) {
        number_zeta_box_t a = *box, b = *box;
        if (horizontal)
            a.top = b.bottom = box->bottom + fractions[trial] * height;
        else
            a.right = b.left = box->left + fractions[trial] * width;
        int left = count(search, &a);
        if (search->fatal)
            return false;
        if (left < 0 || left > roots)
            continue;
        int right = count(search, &b);
        if (search->fatal)
            return false;
        if (right < 0 || left + right != roots)
            continue;
        return isolate(search, &a, left, depth + 1, height_tolerance) &&
               isolate(search, &b, right, depth + 1, height_tolerance);
    }
    errno = ERANGE;
    return false;
}

static int compare_height(const void *left, const void *right)
{
    const number_zeta_box_t *a = left, *b = right;
    long double aa = a->bottom + a->top, bb = b->bottom + b->top;
    return aa < bb ? -1 : aa > bb;
}

/* All roots in an upper-only rectangle count towards its height order. Refine just the selected
 * horizontal rank; earlier and later roots need no individual rectangles or numerical digits. */
static bool select_upper(search_t *search, const number_zeta_box_t *box, int roots,
                          unsigned index, unsigned depth)
{
    if (!index || index > (unsigned)roots || depth > 96) { errno = ERANGE; return false; }
    if (roots == 1)
        return isolate(search, box, roots, depth, .25L);
    const long double fractions[] = {.5L, .375L, .625L, .25L, .75L};
    for (unsigned trial = 0; trial < sizeof(fractions) / sizeof(*fractions); ++trial) {
        number_zeta_box_t lower = *box, upper = *box;
        lower.top = upper.bottom = box->bottom + fractions[trial] * (box->top - box->bottom);
        if (lower.top == box->bottom || lower.top == box->top) continue;
        int below = count(search, &lower);
        if (search->fatal) return false;
        if (below < 0 || below > roots) continue;
        /* Parent and lower contours cover every outer and shared boundary segment. Additivity
         * therefore supplies the upper count without re-evaluating an already certified contour. */
        int above = roots - below;
        return index <= (unsigned)below ? select_upper(search, &lower, below, index, depth + 1) :
            select_upper(search, &upper, above, index - (unsigned)below, depth + 1);
    }
    errno = ERANGE;
    return false;
}

/* A failed count is never replaced by a guessed Newton ordinal. */
bool number_zeta_indexed_box(const long double target[2], long double target_radius, long double right,
                            bool real_target, unsigned index, number_zeta_checkpoint_t checkpoint,
                            void *checkpoint_context, number_zeta_box_t *result)
{
    if (!target || !result || !index || right <= 1 || !isfinite(right) || target_radius < 0) {
        errno = EINVAL;
        return false;
    }
    if (right > 64 || index > 512) {
        errno = ERANGE;
        return false;
    }
    bool unit = target[0] == 1 && target[1] == 0 && target_radius == 0;
    long double gap = (hypotl(target[0] - 1, target[1]) - target_radius) * (1 - 0x1p-40L);
    if (!unit && !(gap > 0)) { errno = ERANGE; return false; }
    if (unit && right < 4) right = 4;
    while (!unit && 3 * exp2l(-right) >= gap && right <= 64) right += 1;
    if (right > 64) { errno = ERANGE; return false; }
    bool zeros = target_radius == 0 && target[0] == 0 && target[1] == 0;
    if (checkpoint && !checkpoint(checkpoint_context)) return false;
    if (zeros) {
        pthread_mutex_lock(&zero_lock);
        bool cached = zero_known[index - 1];
        if (cached) *result = zero_boxes[index - 1];
        pthread_mutex_unlock(&zero_lock);
        if (cached) return true;
    }
    search_t search = {.target = {target[0], target[1]}, .target_error = target_radius,
                       .real_target = real_target, .checkpoint = checkpoint, .checkpoint_context = checkpoint_context};
    /* On the positive real axis zeta is negative below its pole and greater than one above it.
     * Targets in [0,1] therefore admit a contour on the real axis without a boundary root. */
    bool upper_only = fabsl(target[1]) > target_radius ||
        (real_target && target[1] == 0 && target[0] - target_radius >= 0 && target[0] + target_radius <= 1);
    for (unsigned height = 16; height <= 512; height *= 2) {
        number_zeta_box_t box = {0, right, upper_only ? 0 : -(long double)height, height};
        int roots = count(&search, &box);
        if (roots < 0)
            return false;
        if ((unsigned)roots < index)
            continue;
        search.count = 0;
        if (upper_only) {
            if (!select_upper(&search, &box, roots, index, 0) || search.count != 1)
                return false;
            *result = search.roots[0];
        } else {
            if (!isolate(&search, &box, roots, 0, 0x1p-10L))
                return false;
            if (search.count < index)
                continue;
            qsort(search.roots, search.count, sizeof(*search.roots), compare_height);
            for (size_t i = 1; i < search.count; ++i)
                if (search.roots[i - 1].top >= search.roots[i].bottom) {
                    errno = ERANGE;
                    return false;
                }
            *result = search.roots[index - 1];
        }
        if (zeros) {
            pthread_mutex_lock(&zero_lock);
            zero_boxes[index - 1] = *result;
            zero_known[index - 1] = true;
            pthread_mutex_unlock(&zero_lock);
        }
        return true;
    }
    errno = ERANGE;
    return false;
}
