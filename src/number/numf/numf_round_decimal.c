/**
 * @file numf_round_decimal.c
 * @brief Certified decimal quantisation for finite values with a separate binary exponent.
 *
 * A correctly rounded decimal scaling supplies an enclosing pair of dyadic endpoints. Agreement of
 * their integer roundings proves the decimal decision before one final inverse scaling. Exponent
 * and digit-count bounds settle zero and unchanged answers without exponent-sized integers. A
 * floating estimate proposes significant-digit order only; exact endpoint comparisons verify it.
 */
#include <errno.h>
#include <limits.h>
#include <math.h>
#include <stdint.h>

#include "number-t.h"
#define MARS_NUMBER_FLOAT_INTERNAL_ACCESS
#include "number_float.h"
#define MARS_NUMF_MATHS_INTERNAL_ACCESS
#include "numf_maths.h"

static void clear(numf_t **values, size_t count)
{
    for (size_t i = 0; i < count; ++i)
        numf_free(values[i]);
}

static bool scaling_is_exact(const numf_t *source, int64_t places, size_t working)
{
    numf_view_t view;
    if (!numf_borrow(source, &view))
        return false;
    size_t bits = numf_significand_bits(source);
    if (places >= 0) {
        unsigned __int128 factor_bits = (7 * (unsigned __int128)places + 2) / 3 + 1;
        return (unsigned __int128)bits + factor_bits <= working;
    }
    uint64_t magnitude = 0u - (uint64_t)places;
    if (view.count != 1 || magnitude > 27 || bits > working)
        return false;
    /* Only the odd factor can prevent an exact dyadic quotient; a bounded word power proves
     * cancellation without inferring exactness from a rounded floating equality. */
    uint64_t factor = 1;
    for (uint64_t i = 0; i < magnitude; ++i)
        factor *= 5;
    return view.words[0] % factor == 0;
}

/* The one-full-ulp enclosure is deliberately wider than nearest-even's half-ulp error. */
static bool scaled_interval(const numf_t *source, int64_t places, size_t working,
                              numf_t **lower, numf_t **upper)
{
    numf_t *scaled = numf_scaled_decimal(source, places, working);
    if (!scaled)
        return false;
    if (scaling_is_exact(source, places, working)) {
        *lower = scaled;
        *upper = numf_clone(scaled);
        return *upper != NULL;
    }
    __int128 radius_scale = numf_top(scaled) - working;
    if (radius_scale < INT64_MIN || radius_scale > INT64_MAX) {
        numf_free(scaled);
        errno = EOVERFLOW;
        return false;
    }
    uint64_t one = 1;
    numf_t *radius = numf_from_words(&one, 1, (int64_t)radius_scale, false, working + 2);
    *lower = radius ? numf_binary(scaled, radius, NUMF_SUBTRACT, working + 2) : NULL;
    *upper = radius ? numf_binary(scaled, radius, NUMF_ADD, working + 2) : NULL;
    numf_free(radius); numf_free(scaled);
    return *lower && *upper;
}

static bool decimal_order(const numf_t *source, int64_t *order)
{
    __int128 top = numf_top(source);
    long double trial = floorl((long double)(top - 1) * 0.301029995663981195213738894724493027L);
    if (trial <= INT64_MIN || trial >= INT64_MAX) {
        errno = EOVERFLOW;
        return false;
    }
    int64_t exponent = (int64_t)trial;
    numf_t *magnitude = numf_scaled(source, 0, numf_signbit(source), numf_precision(source));
    if (!magnitude)
        return false;
    size_t working = 96;
    bool accepted = false;
    while (working <= 65536) {
        numf_t *t[4] = {0};
        bool ok = scaled_interval(magnitude, -exponent, working, t, t + 1);
        t[2] = ok ? numf_small(1, working + 2) : NULL;
        t[3] = ok ? numf_small(10, working + 2) : NULL;
        if (!t[2] || !t[3]) {
            clear(t, 4);
            break;
        }
        if (numf_order(t[1], t[2]) < 0)
            --exponent;
        else if (numf_order(t[0], t[3]) >= 0)
            ++exponent;
        else if (numf_order(t[0], t[2]) >= 0 && numf_order(t[1], t[3]) < 0)
            accepted = true;
        else if (exponent >= -65536 && exponent <= 65536) {
            /* A bounded exact power can sit on this boundary indefinitely. The facade settles
             * it from the complete stored dyadic instead of treating a rounded equality as proof. */
            clear(t, 4);
            errno = ERANGE;
            break;
        } else
            working *= 2;
        clear(t, 4);
        if (accepted)
            break;
    }
    numf_free(magnitude);
    if (accepted)
        *order = exponent;
    else if (working > 65536)
        errno = ERANGE;
    return accepted;
}

/* These rational bounds enclose log2(10), so no host floating arithmetic decides a shortcut. */
static __int128 scale_bound(int64_t places, bool upper)
{
    int64_t coefficient = ((places >= 0) == upper) ? INT64_C(3321928095) : INT64_C(3321928094);
    __int128 product = (__int128)places * coefficient;
    __int128 quotient = product / INT64_C(1000000000);
    if (upper && product > 0 && product % INT64_C(1000000000))
        ++quotient;
    if (!upper && product < 0 && product % INT64_C(1000000000))
        --quotient;
    return quotient;
}

static int quantise_interval(const numf_t *lower, const numf_t *upper, int64_t places,
                               size_t precision, bool negative, numf_t **answer)
{
    numf_t *a = numf_integral_round(lower, 2), *b = NULL;
    int status = -1;
    bool exact = !numf_order(lower, upper);
    if (a && !exact)
        b = numf_integral_round(upper, 2);
    if (a && (exact || b)) {
        status = 0;
        if (exact || !numf_order(a, b)) {
            *answer = numf_is_zero(a) ? numf_from_words(NULL, 0, 0, negative, precision) :
                                      numf_scaled_decimal(a, -places, precision);
            status = *answer ? 1 : -1;
        }
    }
    numf_free(a); numf_free(b);
    return status;
}

/* Each enclosure has an explicit owner; caller workspaces remain optional. */
static numf_t *round_places(const numf_t *source, int64_t places, size_t precision)
{
    numf_view_t view;
    if (!numf_borrow(source, &view))
        return NULL;
    __int128 top = numf_top(source);
    if (!view.count || (places >= 0 && (__int128)view.scale + places >= 0) ||
        top + scale_bound(places, false) > (__int128)precision + 2)
        return numf_from_words(view.words, view.count, view.scale, view.negative, precision);
    if (top + scale_bound(places, true) <= -1)
        return numf_from_words(NULL, 0, 0, view.negative, precision);
    if (places == INT64_MIN) {
        errno = EOVERFLOW;
        return NULL;
    }
    uint64_t magnitude = places < 0 ? 0u - (uint64_t)places : (uint64_t)places;
    if (magnitude <= 27) {
        /* For positive places the enlarged product is exact. For division by5^k, a non-half
         * differs from a half by at least2^min(scale-k,-1)/5^k. After the unchanged shortcut,
         * this budget makes scaling error smaller than half that distance. A rounded halfway
         * is consequently a true halfway; odd-denominator division cannot create a false tie. */
        size_t factor_bits = (7 * magnitude + 2) / 3 + 1;
        if (precision > SIZE_MAX - factor_bits - 8) {
            errno = EOVERFLOW;
            return NULL;
        }
        size_t working = precision + factor_bits + 8;
        numf_t *scaled = numf_scaled_decimal(source, places, working);
        numf_t *integer = scaled ? numf_integral_round(scaled, 2) : NULL;
        numf_t *result = integer ? numf_scaled_decimal(integer, -places, precision) : NULL;
        numf_free(scaled); numf_free(integer);
        return result;
    }
    for (size_t guard = 32; guard <= 65536; guard *= 2) {
        if (precision > SIZE_MAX - guard - 2 || !num_precision_valid(precision + guard + 2)) {
            errno = EOVERFLOW;
            return NULL;
        }
        size_t working = precision + guard;
        numf_t *t[2] = {0}, *result = NULL;
        bool ok = scaled_interval(source, places, working, t, t + 1);
        int status = ok ? quantise_interval(t[0], t[1], places, precision, view.negative, &result) : -1;
        clear(t, 2);
        if (status)
            return result;
    }
    errno = ERANGE;
    return NULL;
}

/* Native integer bounds verify the trial order using the very enclosure that will be rounded. */
static numf_t *round_significant_short(const numf_t *source, unsigned digits, size_t precision,
                                      num_display_t *display)
{
    static const uint64_t powers[] = {
        [ 0] = UINT64_C(1),
        [ 1] = UINT64_C(10),
        [ 2] = UINT64_C(100),
        [ 3] = UINT64_C(1000),
        [ 4] = UINT64_C(10000),
        [ 5] = UINT64_C(100000),
        [ 6] = UINT64_C(1000000),
        [ 7] = UINT64_C(10000000),
        [ 8] = UINT64_C(100000000),
        [ 9] = UINT64_C(1000000000),
        [10] = UINT64_C(10000000000),
        [11] = UINT64_C(100000000000),
        [12] = UINT64_C(1000000000000),
        [13] = UINT64_C(10000000000000),
        [14] = UINT64_C(100000000000000),
        [15] = UINT64_C(1000000000000000),
        [16] = UINT64_C(10000000000000000),
        [17] = UINT64_C(100000000000000000),
        [18] = UINT64_C(1000000000000000000),
        [19] = UINT64_C(10000000000000000000),
    };
    numf_view_t original;
    if (!numf_borrow(source, &original))
        return NULL;
    __int128 top = numf_top(source), bits = top - original.scale;
    if (bits > INT64_MAX) {
        errno = EOVERFLOW;
        return NULL;
    }
    numf_view_t normalised = original;
    normalised.scale = -(int64_t)bits;
    long double leading = fabsl(numf_trial_value(&normalised));
    long double trial = floorl(log10l(leading) + (long double)top *
                              0.301029995663981195213738894724493027L);
    __int128 exponent = (__int128)digits - 1 - (__int128)trial;
    if (trial <= INT64_MIN || trial >= INT64_MAX || exponent <= INT64_MIN || exponent >= INT64_MAX) {
        errno = EOVERFLOW;
        return NULL;
    }
    int64_t places = (int64_t)exponent;
    uint64_t lower_words[2], upper_words[2];
    numf_view_t minimum = {.precision = 128}, maximum = {.precision = 128};
    if (digits < 20) {
        minimum.words = powers + digits - 1;
        maximum.words = powers + digits;
        minimum.count = maximum.count = 1;
    } else {
        unsigned exponent10 = digits - 1;
        unsigned __int128 lower = 1, step = 10;
        while (exponent10) {
            if (exponent10 & 1) lower *= step;
            exponent10 >>= 1;
            if (exponent10) step *= step;
        }
        unsigned __int128 upper = lower * 10;
        lower_words[0] = (uint64_t)lower; lower_words[1] = (uint64_t)(lower >> 64);
        upper_words[0] = (uint64_t)upper; upper_words[1] = (uint64_t)(upper >> 64);
        minimum.words = lower_words;
        maximum.words = upper_words;
        minimum.count = lower_words[1] ? 2 : 1;
        maximum.count = upper_words[1] ? 2 : 1;
    }
    for (size_t guard = 32; guard <= 65536;) {
        if (precision > SIZE_MAX - guard - 2 || !num_precision_valid(precision + guard + 2)) {
            errno = EOVERFLOW;
            return NULL;
        }
        numf_t *lower = NULL, *upper = NULL, *result = NULL;
        bool ok = scaled_interval(source, places, precision + guard, &lower, &upper);
        numf_view_t low_magnitude, high_magnitude;
        if (!ok || !numf_borrow(original.negative ? upper : lower, &low_magnitude) ||
            !numf_borrow(original.negative ? lower : upper, &high_magnitude)) {
            numf_free(lower); numf_free(upper);
            return NULL;
        }
        low_magnitude.negative = high_magnitude.negative = false;
        int status = 0;
        if (numf_order_views(&high_magnitude, &minimum) < 0)
            ++places;
        else if (numf_order_views(&low_magnitude, &maximum) >= 0)
            --places;
        else if (numf_order_views(&low_magnitude, &minimum) >= 0 &&
                 numf_order_views(&high_magnitude, &maximum) < 0) {
            uint64_t distance = places < 0 ? 0u - (uint64_t)places : (uint64_t)places;
            status = quantise_interval(lower, upper, places, precision, original.negative, &result);
            if (!status && distance <= 27) {
                result = round_places(source, places, precision);
                status = result ? 1 : -1;
            }
            if (!status)
                guard *= 2;
        } else if (places >= -65536 && places <= 65536) {
            errno = ERANGE;
            status = -1;
        } else {
            guard *= 2;
        }
        numf_free(lower); numf_free(upper);
        if (status) {
            if (result)
                *display = places ? NUM_DISPLAY_FLOATING : NUM_DISPLAY_EXACT;
            return result;
        }
    }
    errno = ERANGE;
    return NULL;
}

/* Compact exponent work is independent of both decimal magnitude and the ambient default precision. */
numf_t *numf_round_decimal(const numf_t *source, int64_t parameter, bool significant, size_t precision,
                          num_display_t *display)
{
    if (!source || !precision || (significant && parameter <= 0)) {
        errno = EINVAL;
        return NULL;
    }
    num_display_t selected = parameter ? NUM_DISPLAY_FLOATING : NUM_DISPLAY_EXACT;
    numf_t *result = NULL;
    if (numf_is_zero(source)) {
        selected = significant ? NUM_DISPLAY_INHERIT : selected;
        result = numf_with_precision(source, precision);
        goto finish;
    }
    if (significant && (unsigned __int128)3 * (parameter - 1) > (unsigned __int128)precision + 2) {
        /* Extra digits prove numerical identity, but an integer-place request still selects
         * integer presentation. Most sources lie strictly outside that narrow order window. */
        __int128 top = numf_top(source);
        int64_t scale = 1 - parameter;
        if (top + scale_bound(scale, true) > 0 && top + scale_bound(scale, false) < 5) {
            int64_t order;
            if (!decimal_order(source, &order))
                return NULL;
            selected = order == parameter - 1 ? NUM_DISPLAY_EXACT : NUM_DISPLAY_FLOATING;
        }
        result = numf_with_precision(source, precision);
        goto finish;
    }
    if (significant && (parameter < 20 || (parameter < 39 && precision <= 128))) {
        result = round_significant_short(source, (unsigned)parameter, precision, &selected);
        goto finish;
    }
    int64_t places = parameter;
    if (significant) {
        int64_t order;
        if (!decimal_order(source, &order))
            return NULL;
        __int128 exponent = (__int128)parameter - 1 - order;
        if (exponent < INT64_MIN || exponent > INT64_MAX) {
            errno = EOVERFLOW;
            return NULL;
        }
        places = (int64_t)exponent;
    }
    selected = places ? NUM_DISPLAY_FLOATING : NUM_DISPLAY_EXACT;
    result = round_places(source, places, precision);
finish:
    if (result && display)
        *display = selected;
    return result;
}
