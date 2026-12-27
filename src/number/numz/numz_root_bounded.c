/**
 * @file numz_root_bounded.c
 * @brief Exact borrowed-span nth roots with checked reusable Newton workspace.
 *
 * A floating leading-word estimate seeds short integer Newton iterations. Larger roots first solve
 * a shorter high prefix and refine its shifted enclosure through a residual quotient. Root degree
 * and prefix length choose the shared exact or bounded quotient policy, including cube-root callers.
 * An exact quotient gives the floor root or one above it. Rounded consumers can instead accept a
 * bounded quotient only when its complete root interval rounds identically. Prefix consumers carry
 * a wider proved certificate, absorbed by twelve additional prefix bits at the next level. An exact
 * algebraic residual settles ambiguous cube results without cubing the full root. Small frames use automatic
 * storage; wider frames reserve checked scratch without constructing intermediate numerical owners.
 * The first exact quotient verifies a floating upper bound, with a power-of-two fallback when needed.
 * Powers, quotients and weighted sums share buffers. The same exact residual supplies a requested
 * remainder or inexactness witness. Wide products and divisions retain their owning modules'
 * recursive algorithms and explicit workspace bounds.
 */
#include <errno.h>
#include <limits.h>
#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

#define MARS_NUMZ_WORDS_INTERNAL_ACCESS
#include "numz_words.h"
#define MARS_NUMZ_MULTIPLY_INTERNAL_ACCESS
#include "numz_multiply.h"
#define MARS_NUMZ_PRODUCTS_INTERNAL_ACCESS
#include "numz_products.h"
#define MARS_NUMZ_DIVIDE_INTERNAL_ACCESS
#include "numz_divide.h"
#define MARS_NUMZ_SHIFT_INTERNAL_ACCESS
#include "numz_shift.h"
#define MARS_NUMZ_ROOT_INTERNAL_ACCESS
#include "numz_root.h"

_Static_assert((unsigned)NUMZ_ROOT_BOUNDED_WORDS < (unsigned)NUMZ_MULTIPLY_RECURSIVE_WORDS &&
               (unsigned)NUMZ_ROOT_BOUNDED_WORDS < (unsigned)NUMZ_SQUARE_RECURSIVE_WORDS,
               "Bounded roots require non-recursive products without multiply workspace");

static int order(const uint64_t *left, size_t nl, const uint64_t *right, size_t nr)
{
    if (nl != nr)
        return nl > nr ? 1 : -1;
    while (nl) {
        --nl;
        if (left[nl] != right[nl])
            return left[nl] > right[nl] ? 1 : -1;
    }
    return 0;
}

static size_t upper_bound(uint64_t *root, size_t count, size_t bit)
{
    memset(root, 0, count * sizeof(*root));
    root[bit / 64] = UINT64_C(1) << (bit % 64);
    return bit / 64 + 1;
}

/* Prefix extraction and exact binary scaling share the selected word kernels; all spans are disjoint. */
static size_t right_prefix(uint64_t *output, const uint64_t *input, size_t count, size_t bits)
{
    size_t whole = bits / 64, used = count - whole;
    unsigned part = bits % 64;
    if (part)
        numz_shift_right_words_discard(output, input + whole, used, part);
    else
        memcpy(output, input + whole, used * sizeof(*output));
    return used - !output[used - 1];
}

static size_t left_span(uint64_t *output, const uint64_t *input, size_t count, size_t bits)
{
    if (!count)
        return 0;
    size_t whole = bits / 64;
    unsigned part = bits % 64;
    memset(output, 0, whole * sizeof(*output));
    if (!part) {
        memcpy(output + whole, input, count * sizeof(*output));
        return whole + count;
    }
    uint64_t carry = numz_shift_left_words(output + whole, input, count, part);
    output[whole + count] = carry;
    return whole + count + (carry != 0);
}

typedef struct {
    uint64_t *power, *temporary, *quotient, *division_remainder;
    uint64_t *workspace, *weighted, *next, *products;
} root_frame_t;

/* Prefixes need a proved error below 2048 root units, never their exact remainder. */
static size_t root_words_work(const uint64_t *input, size_t count, unsigned long degree,
                                uint64_t *root, uint64_t *remainder, size_t *remainder_count,
                                bool *inexact, unsigned rounding_bits);

/* The upper quotient Q omits low triangular products, with Q-B<=floor(abs(E)/D)<=Q,
 * B=2*(nu-np+2)+4. Another unit covers negative Euclidean division and one covers the
 * Newton/root remainder. Only the complete root interval can settle final rounding. */
static size_t bounded_root_correction(const root_frame_t *frame, size_t residual, size_t np,
                                       size_t ns, bool negative, uint64_t *root, uint64_t *radius)
{
    if (np < 3 || np > 128 || residual < np || residual > 511)
        return SIZE_MAX;
    unsigned normalise = (unsigned)__builtin_clzll(frame->power[np - 1]);
    uint64_t *u = frame->workspace, *v = u + residual + 2;
    size_t nu = residual;
    if (normalise) {
        uint64_t extra = numz_shift_left_words(u, frame->next, residual, normalise);
        u[nu] = extra;
        nu += extra != 0;
        numz_shift_left_words(v, frame->power, np, normalise);
    } else {
        memcpy(u, frame->next, residual * sizeof(*u));
        memcpy(v, frame->power, np * sizeof(*v));
    }
    u[nu] = 0;
    size_t nq = num_integer_divide_bounded_words(frame->quotient, u, nu, v, np);
    if (negative) {
        if (nq)
            nq = numz_words_increment(frame->quotient, frame->quotient, nq);
        else {
            frame->quotient[0] = 1;
            nq = 1;
        }
    }
    *radius = 2 * (nu - np + 2) + 6;
    return negative ? numz_words_sub_magnitude(root, frame->weighted, frame->quotient, ns, nq) :
                      numz_multiply_add_spans(root, frame->weighted, ns, frame->quotient, nq);
}

static bool rounded_root_interior(const uint64_t *root, unsigned discarded, uint64_t radius)
{
    uint64_t low = root[0] & ((UINT64_C(1) << discarded) - 1);
    uint64_t halfway = UINT64_C(1) << (discarded - 1);
    return radius < halfway && (low + radius < halfway || low > halfway + radius);
}

/* A is within 2048 units of the root of floor(N/2^(3h)), so |S-r|<2049*2^h for S=A*2^h. Write
 * E=floor(N/2^(2h))-A^3*2^h. The correction q=floor(E/(3*A^2)) is exactly
 * floor((N-S^3)/(3*S^2)), but its division operates on the shorter residual and prefix square.
 * Euclidean division handles either sign of E. For delta=r-S,
 * Newton(S)-r=delta^2/S+delta^3/(3*S^2)<1 with h=floor((k-2)/2)-12 for k>=129,
 * even when S is above r. The twelve extra prefix bits absorb its whole error certificate.
 * Thus T=S+q is floor(r) or one above it. With D the residual division remainder,
 * N-T^3=(D*2^(2h)+(N mod 2^(2h)))-q^2*(3*S+q). These shorter products give the exact
 * correction and remainder. If T is one too high, add T^3-(T-1)^3=3*T^2-3*T+1. */
static size_t progressive_cube_step(const uint64_t *input, size_t count, size_t root_bits,
                                     uint64_t *root, uint64_t *remainder, size_t *remainder_count,
                                     bool *inexact, unsigned rounding_bits, const root_frame_t *frame)
{
    size_t shift = (root_bits - 2) / 2 - 12;
    size_t prefix = right_prefix(frame->power, input, count, 3 * shift);
    size_t nr = root_words_work(frame->power, prefix, 3, root, NULL, NULL, NULL, UINT_MAX);
    if (nr == SIZE_MAX)
        return SIZE_MAX;
    size_t np = numz_multiply_square(frame->power, root, nr, frame->products);
    size_t cube = numz_multiply_words(frame->temporary, frame->power, np, root, nr, frame->products);
    size_t upper = right_prefix(frame->next, input, count, 2 * shift);
    size_t lower = left_span(frame->weighted, frame->temporary, cube, shift);
    bool negative;
    size_t residual = numz_multiply_difference(frame->next, frame->next, upper, frame->weighted, lower, &negative);
    uint64_t carry = numz_words_mul_word(frame->power, frame->power, np, 3);
    frame->power[np] = carry;
    np += carry != 0;
    size_t ns = left_span(frame->weighted, root, nr, shift);
    if (rounding_bits) {
        uint64_t radius;
        size_t candidate = bounded_root_correction(frame, residual, np, ns, negative, root, &radius);
        /* The bounded quotient contributes at most 1026 units here. The Euclidean
         * adjustment and Newton error keep the entire prefix error below 2048 units. */
        if (candidate != SIZE_MAX && rounding_bits == UINT_MAX)
            return candidate;
        if (candidate != SIZE_MAX && rounded_root_interior(root, rounding_bits, radius)) {
            *inexact = true;
            return candidate;
        }
    }
    size_t nq = 0, nd = residual;
    if (order(frame->next, residual, frame->power, np) >= 0) {
        if (np == 1) {
            numz_word_division_t division = numz_words_div_word(frame->quotient, frame->next, residual, frame->power[0]);
            nq = division.quotient_count;
            frame->division_remainder[0] = division.remainder;
            nd = division.remainder != 0;
        } else {
            numz_divide_plan_t plan = numz_divide_plan(residual, np);
            nq = plan.execute(frame->quotient, frame->division_remainder, frame->next, residual,
                                frame->power, np, frame->workspace, &nd);
        }
    } else if (residual)
        memcpy(frame->division_remainder, frame->next, residual * sizeof(*input));
    if (negative && nd) {
        if (nq)
            nq = numz_words_increment(frame->quotient, frame->quotient, nq);
        else {
            frame->quotient[0] = 1;
            nq = 1;
        }
        nd = numz_words_sub_magnitude(frame->division_remainder, frame->power, frame->division_remainder, np, nd);
    }
    nr = negative ? numz_words_sub_magnitude(root, frame->weighted, frame->quotient, ns, nq) :
                    numz_multiply_add_spans(root, frame->weighted, ns, frame->quotient, nq);
    if (rounding_bits == UINT_MAX)
        return nr;
    if (rounding_bits) {
        uint64_t low = root[0] & ((UINT64_C(1) << rounding_bits) - 1);
        uint64_t halfway = UINT64_C(1) << (rounding_bits - 1);
        /* r lies in [T-1,T+1). Away from the midpoint and its two neighbours,
         * every point in this interval rounds identically after discarding the guard bits.
         * The private rounded caller needs no exact root or exactness witness there. */
        if (low + 1 < halfway || low > halfway + 1) {
            *inexact = true;
            return nr;
        }
    }
    carry = numz_words_mul_word(frame->weighted, frame->weighted, ns, 3);
    frame->weighted[ns] = carry;
    ns += carry != 0;
    ns = negative ? numz_words_sub_magnitude(frame->weighted, frame->weighted, frame->quotient, ns, nq) :
                    numz_multiply_add_spans(frame->weighted, frame->weighted, ns, frame->quotient, nq);
    size_t square = nq ? numz_multiply_square(frame->temporary, frame->quotient, nq, frame->products) : 0;
    size_t correction = square ? numz_multiply_words(frame->next, frame->temporary, square,
                                                       frame->weighted, ns, frame->products) : 0;
    size_t tail_bits = 2 * shift, whole = tail_bits / 64;
    unsigned part = tail_bits % 64;
    size_t tail = left_span(frame->weighted, frame->division_remainder, nd, tail_bits);
    if (!nd) {
        tail = whole + (part != 0);
        if (part)
            frame->weighted[whole] = 0;
    }
    memcpy(frame->weighted, input, whole * sizeof(*input));
    if (part)
        frame->weighted[whole] |= input[whole] & ((UINT64_C(1) << part) - 1);
    while (tail && !frame->weighted[tail - 1])
        --tail;
    bool too_high;
    size_t difference = numz_multiply_difference(frame->quotient, frame->weighted, tail,
                                                   frame->next, correction, &too_high);
    if (too_high && (remainder || inexact)) {
        np = numz_multiply_square(frame->power, root, nr, frame->products);
        carry = numz_words_mul_word(frame->power, frame->power, np, 3);
        frame->power[np] = carry;
        np += carry != 0;
        carry = numz_words_mul_word(frame->temporary, root, nr, 3);
        frame->temporary[nr] = carry;
        size_t nt = nr + (carry != 0);
        np = numz_words_sub_magnitude(frame->power, frame->power, frame->temporary, np, nt);
        np = numz_words_increment(frame->power, frame->power, np);
        difference = numz_words_sub_magnitude(frame->quotient, frame->power, frame->quotient, np, difference);
    }
    if (too_high)
        nr = numz_words_decrement(root, root, nr);
    if (inexact)
        *inexact = difference != 0;
    if (remainder) {
        memcpy(remainder, frame->quotient, difference * sizeof(*input));
        *remainder_count = difference;
    }
    return nr;
}

/* Let A be the floor root of floor(N/2^(n*h)), or one above it, and S=A*2^h.
 * The true root lies in (S-2^h,S+2^h), including the truncated input's unknown tail.
 * For h=floor((root_bits-bits(n)-3)/2), the exact Newton overshoot is <1:
 * (n-1)*delta^2/(2*S)*(1+delta/S)^(n-2) < n*2^(2*h-root_bits+1) <=1/4.
 * The residual E=floor(N/2^((n-1)*h))-A^n*2^h therefore gives
 * Euclidean division gives T=S+floor(E/(n*A^(n-1))) in
 * {floor(root_n(N)), floor(root_n(N))+1}, even for a negative residual.
 * All powers and the correction division use the shorter prefix. Rounded consumers may
 * omit the final full-width power only when this complete interval avoids their midpoint. */
static size_t progressive_root_step(const uint64_t *input, size_t count, size_t root_bits,
                                     unsigned long degree, uint64_t *root, bool *settled,
                                     unsigned rounding_bits, const root_frame_t *frame)
{
    unsigned order_bits = 64u - (unsigned)__builtin_clzl(degree);
    size_t shift = (root_bits - order_bits - 3) / 2;
    size_t prefix = right_prefix(frame->power, input, count, degree * shift);
    size_t nr = root_words_work(frame->power, prefix, degree, root, NULL, NULL, NULL, UINT_MAX);
    if (nr == SIZE_MAX)
        return SIZE_MAX;
    size_t np = numz_power_words(frame->power, root, nr, degree - 1, frame->temporary, frame->products);
    size_t power = numz_multiply_words(frame->temporary, frame->power, np, root, nr, frame->products);
    size_t upper = right_prefix(frame->next, input, count, (degree - 1) * shift);
    size_t lower = left_span(frame->weighted, frame->temporary, power, shift);
    bool negative;
    size_t residual = numz_multiply_difference(frame->next, frame->next, upper, frame->weighted, lower, &negative);
    uint64_t carry = numz_words_mul_word(frame->power, frame->power, np, degree);
    frame->power[np] = carry;
    np += carry != 0;
    size_t ns = left_span(frame->weighted, root, nr, shift), nq = 0, rest = residual;
    if (rounding_bits && rounding_bits != UINT_MAX) {
        uint64_t radius;
        size_t candidate = bounded_root_correction(frame, residual, np, ns, negative, root, &radius);
        if (candidate != SIZE_MAX && rounded_root_interior(root, rounding_bits, radius)) {
            *settled = true;
            return candidate;
        }
    }
    if (order(frame->next, residual, frame->power, np) >= 0) {
        if (np == 1) {
            numz_word_division_t division = numz_words_div_word(frame->quotient, frame->next, residual, frame->power[0]);
            nq = division.quotient_count;
            rest = division.remainder != 0;
        } else {
            numz_divide_plan_t plan = numz_divide_plan(residual, np);
            nq = plan.execute(frame->quotient, frame->division_remainder, frame->next, residual,
                                frame->power, np, frame->workspace, &rest);
        }
    }
    if (negative && rest) {
        if (nq)
            nq = numz_words_increment(frame->quotient, frame->quotient, nq);
        else {
            frame->quotient[0] = 1;
            nq = 1;
        }
    }
    nr = negative ? numz_words_sub_magnitude(root, frame->weighted, frame->quotient, ns, nq) :
                    numz_multiply_add_spans(root, frame->weighted, ns, frame->quotient, nq);
    if (rounding_bits == UINT_MAX) {
        *settled = true;
        return nr;
    }
    if (rounding_bits) {
        uint64_t low = root[0] & ((UINT64_C(1) << rounding_bits) - 1);
        uint64_t halfway = UINT64_C(1) << (rounding_bits - 1);
        *settled = low + 1 < halfway || low > halfway + 1;
    }
    return nr;
}

static size_t leading_seed(const uint64_t *input, size_t count, size_t bits,
                            unsigned long degree, uint64_t *root)
{
    uint64_t high = input[count - 1];
    unsigned normalise = (unsigned)__builtin_clzll(high);
    high <<= normalise;
    if (normalise && count > 1)
        high |= input[count - 2] >> (64 - normalise);
    size_t binary = (bits - 1) / degree;
    double fraction = ldexp((double)high, -63);
    double leading = degree == 3 ? cbrt(ldexp(fraction, (int)((bits - 1) % degree))) :
                                  exp2((log2(fraction) + (double)((bits - 1) % degree)) / (double)degree);
    if (!(leading >= 1 && leading < 2))
        return upper_bound(root, count, binary + 1);
    uint64_t significand = (uint64_t)(leading * 0x1p52) + 8;
    if (significand >= (UINT64_C(1) << 53))
        return upper_bound(root, count, binary + 1);
    memset(root, 0, count * sizeof(*root));
    if (binary < 52) {
        unsigned shift = (unsigned)(52 - binary);
        root[0] = (significand + (UINT64_C(1) << shift) - 1) >> shift;
        return 1;
    }
    size_t shift = binary - 52, whole = shift / 64;
    unsigned part = (unsigned)(shift % 64);
    root[whole] = significand << part;
    uint64_t carry = part ? significand >> (64 - part) : 0;
    if (carry)
        root[whole + 1] = carry;
    return whole + 1 + (carry != 0);
}

/* B=2^64=3*((B-1)/3)+1. Each residual r is at most two, so
 * floor((r*B+w)/3)=r*((B-1)/3)+floor(w/3)+floor((r+w%3)/3).
 * Constant word division compiles to a multiply, avoiding dependent wide divides in cube Newton steps. */
static size_t divide_newton_sum(uint64_t *output, const uint64_t *input, size_t count, unsigned long degree)
{
    if (degree != 3)
        return numz_words_div_word(output, input, count, degree).quotient_count;
    uint64_t residual = 0;
    for (size_t i = count; i; --i) {
        uint64_t word = input[i - 1], quotient = word / 3;
        uint64_t next = residual + word - 3 * quotient;
        bool correction = next >= 3;
        output[i - 1] = quotient + residual * UINT64_C(0x5555555555555555) + correction;
        residual = next - 3 * correction;
    }
    return count - !output[count - 1];
}

/* Reuse one word frame at each refinement level, freeing every dynamic frame before returning. */
static size_t root_words_work(const uint64_t *input, size_t count, unsigned long degree,
                                uint64_t *root, uint64_t *remainder, size_t *remainder_count,
                                bool *inexact, unsigned rounding_bits)
{
    size_t limit = SIZE_MAX / sizeof(uint64_t);
    if (count > (SIZE_MAX - 128) / 128) {
        errno = EOVERFLOW;
        return SIZE_MAX;
    }
    if (remainder_count)
        *remainder_count = 0;
    if (!count) {
        if (inexact)
            *inexact = false;
        return 0;
    }
    size_t bits = count * 64 - (unsigned)__builtin_clzll(input[count - 1]);
    if (degree >= bits) {
        root[0] = 1;
        if (inexact)
            *inexact = count != 1 || input[0] != 1;
        if (remainder) {
            bool negative;
            *remainder_count = numz_multiply_difference(remainder, input, count, root, 1, &negative);
        }
        return 1;
    }
    size_t division_slots = 2 * count + 2, product_slots = 0, slots = 10 * count + 12;
    if (count > NUMZ_ROOT_BOUNDED_WORDS) {
        size_t product = numz_multiply_workspace_words(2 * count + 2, 2 * count + 2);
        size_t square = numz_square_workspace_words(2 * count + 2);
        if (count >= 48)
            division_slots = numz_divide_recursive_storage_words(count);
        product_slots = product > square ? product : square;
        size_t frame = 8 * count + 10;
        if (product_slots == SIZE_MAX || division_slots == SIZE_MAX || division_slots > limit - frame ||
            product_slots > limit - frame - division_slots) {
            errno = EOVERFLOW;
            return SIZE_MAX;
        }
        slots = frame + division_slots + product_slots;
    }
    uint64_t local[10 * NUMZ_ROOT_BOUNDED_WORDS + 12];
    uint64_t *storage = count <= NUMZ_ROOT_BOUNDED_WORDS ? local : malloc(slots * sizeof(*storage));
    if (!storage)
        return SIZE_MAX;
    uint64_t *power = storage, *temporary = power + 2 * count + 2;
    uint64_t *quotient = temporary + 2 * count + 2, *division_remainder = quotient + count + 1;
    uint64_t *workspace = division_remainder + count + 1, *weighted = workspace + division_slots;
    uint64_t *next = weighted + count + 2, *products = product_slots ? next + count + 2 : NULL;
    bool progressive = degree == 3 && (bits - 1) / 3 >= 128;
    bool general = degree >= 4 && degree <= 100 && (bits - 1) / degree >= 127, settled = false;
    root_frame_t frame = {power, temporary, quotient, division_remainder, workspace, weighted, next, products};
    size_t nr = progressive ? progressive_cube_step(input, count, (bits - 1) / 3 + 1, root,
                                                      remainder, remainder_count, inexact, rounding_bits, &frame) :
                general ? progressive_root_step(input, count, (bits - 1) / degree + 1, degree,
                                                   root, &settled, rounding_bits, &frame) :
                          leading_seed(input, count, bits, degree, root);
    if (nr == SIZE_MAX || progressive || settled) {
        if (settled && inexact)
            *inexact = true;
        if (storage != local)
            free(storage);
        return nr;
    }
    size_t np, final_power_count = 0;
    bool first = !general;
    for (;;) {
        final_power_count = 0;
        np = degree == 3 ? numz_multiply_square(power, root, nr, products) :
                           numz_power_words(power, root, nr, degree - 1, temporary, products);
        if (!first) {
            /* This root is at least the floor root; a complete power <= input proves equality. */
            final_power_count = numz_multiply_words(temporary, power, np, root, nr, products);
            if (order(temporary, final_power_count, input, count) <= 0)
                break;
            final_power_count = 0;
        }
        size_t nq = 0;
        if (order(input, count, power, np) >= 0) {
            if (np == 1) {
                nq = numz_words_div_word(quotient, input, count, power[0]).quotient_count;
            } else {
                size_t unused;
                if (count <= NUMZ_ROOT_BOUNDED_WORDS)
                    nq = numz_divide_magnitudes(quotient, division_remainder, input, count,
                                                 power, np, workspace, &unused);
                else {
                    numz_divide_plan_t plan = numz_divide_plan(count, np);
                    nq = plan.execute(quotient, division_remainder, input, count, power, np, workspace, &unused);
                }
            }
        }
        if (first && order(quotient, nq, root, nr) > 0) {
            nr = upper_bound(root, count, (bits - 1) / degree + 1);
            first = false;
            continue;
        }
        first = false;
        uint64_t carry = numz_words_mul_word(weighted, root, nr, degree - 1);
        weighted[nr] = carry;
        size_t nw = nr + (carry != 0);
        nw = numz_multiply_add_spans(weighted, weighted, nw, quotient, nq);
        size_t nn = divide_newton_sum(next, weighted, nw, degree);
        if (order(next, nn, root, nr) >= 0)
            break;
        nr = nn;
        memcpy(root, next, nr * sizeof(*root));
    }
    if (remainder || inexact) {
        if (!final_power_count)
            final_power_count = numz_multiply_words(temporary, power, np, root, nr, products);
        if (inexact)
            *inexact = order(input, count, temporary, final_power_count) != 0;
        if (remainder) {
            bool negative;
            *remainder_count = numz_multiply_difference(remainder, input, count, temporary, final_power_count, &negative);
        }
    }
    if (storage != local)
        free(storage);
    return nr;
}

/* Exact integer consumers always request the complete final correction and witness. */
size_t numz_root_words(const uint64_t *input, size_t count, unsigned long degree,
                        uint64_t *root, uint64_t *remainder, size_t *remainder_count, bool *inexact)
{
    return root_words_work(input, count, degree, root, remainder, remainder_count, inexact, 0);
}

/* Guarded real consumers can omit a correction only when its whole interval rounds identically. */
size_t numz_root_rounded_words(const uint64_t *input, size_t count, unsigned long degree,
                               unsigned discarded, bool source_tail, uint64_t *root)
{
    bool inexact;
    size_t used = root_words_work(input, count, degree, root, NULL, NULL, &inexact, discarded);
    if (used == SIZE_MAX || !used)
        return used;
    uint64_t low = root[0] & ((UINT64_C(1) << discarded) - 1);
    uint64_t halfway = UINT64_C(1) << (discarded - 1);
    bool odd = (root[0] >> discarded) & 1;
    bool upward = low > halfway || (low == halfway && (odd || inexact || source_tail));
    numz_shift_right_words_discard(root, root, used, discarded);
    used -= !root[used - 1];
    if (upward && !used) {
        root[0] = 1;
        return 1;
    }
    return upward ? numz_words_increment(root, root, used) : used;
}

/* Retain the cube family's existing interface while sharing the complete rounding decision. */
size_t numz_cube_root_rounded_words(const uint64_t *input, size_t count, unsigned discarded,
                                    bool source_tail, uint64_t *root)
{
    return numz_root_rounded_words(input, count, 3, discarded, source_tail, root);
}
