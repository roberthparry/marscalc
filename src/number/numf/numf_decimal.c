/**
 * @file numf_decimal.c
 * @brief Single-rounding decimal scaling for finite ordinary and growing named values.
 *
 * Powers of five carry the non-binary factor; a separate binary scale supplies the power of two.
 * Exact short powers use borrowed word views. Larger powers retain an explicit accumulated error,
 * and an exact-factor flag settles representable halfway cases without an endless interval retry.
 */
#include <errno.h>
#include <fenv.h>
#include <float.h>
#include <limits.h>
#include <math.h>
#include <stdint.h>

#include "number-t.h"
#define MARS_NUMBER_FLOAT_INTERNAL_ACCESS
#include "number_float.h"
#define MARS_NUMBER_INTEGER_INTERNAL_ACCESS
#include "number_integer.h"
#define MARS_NUMF_MATHS_INTERNAL_ACCESS
#include "numf_maths.h"
#define MARS_NUMF_ARITHMETIC_INTERNAL_ACCESS
#include "numf_arithmetic.h"

typedef struct {
    const numf_t *source;
    uint64_t magnitude;
    int64_t exponent;
    size_t precision;
    bool named;
    uint64_t word;
} decimal_request_t;

static unsigned word_bits(uint64_t value)
{
    return 64 - (unsigned)__builtin_clzll(value);
}

static numf_t *persistent(numf_t *value)
{
    if (value && !numf_escape(&value)) { numf_free(value); return NULL; }
    return value;
}

/* Only a genuine third product word needs stack digits and the general retained-span entry. */
static __attribute__((noinline)) numf_t *round_three_word_product(unsigned __int128 pair, uint64_t high,
                                                                 __int128 scale, bool negative, size_t precision)
{
    uint64_t product[] = {(uint64_t)pair, (uint64_t)(pair >> 64), high};
    return numf_round_scaled_words(product, 3, scale, negative, precision, 0);
}

/* Short factors enter the existing exact pair/span and word-quotient kernels directly.
 * The original scale stays wide until the shared final-rounding factory has normalised it. */
static numf_t *word_product(const numf_view_t *source, uint64_t factor, int64_t exponent, size_t precision)
{
    if (!source->count) return numf_from_words(NULL, 0, 0, source->negative, precision);
    __int128 scale = (__int128)source->scale + exponent;
    if (exponent > 0 && source->count <= 2) {
        if (source->count == 1)
            return numf_round_exact_pair((unsigned __int128)source->words[0] * factor,
                                         scale, source->negative, precision);
        unsigned __int128 low = (unsigned __int128)source->words[0] * factor;
        unsigned __int128 high = (unsigned __int128)source->words[1] * factor + (uint64_t)(low >> 64);
        unsigned __int128 pair = (unsigned __int128)(uint64_t)high << 64 | (uint64_t)low;
        return high >> 64 ? round_three_word_product(pair, (uint64_t)(high >> 64), scale,
                                                     source->negative, precision) :
                            numf_round_exact_pair(pair, scale, source->negative, precision);
    }
    if (exponent < 0 && source->count == 1 && precision <= 128)
        return numf_divide_word(source->words[0], factor, scale, source->negative, precision);
    if (scale < INT64_MIN || scale > INT64_MAX) { errno = EOVERFLOW; return NULL; }
    numf_view_t shifted = *source;
    shifted.scale = (int64_t)scale;
    numf_view_t divisor = {.words = &factor, .count = 1, .precision = 64};
    return numf_binary_views(&shifted, &divisor, exponent < 0 ? NUMF_DIVIDE : NUMF_MULTIPLY, precision);
}

/* The caller owns both arguments; the exactness flag follows the unrounded product's bit bound. */
static bool power_product(numf_t **left, const numf_t *right, size_t working, bool *exact)
{
    size_t a = numf_significand_bits(*left), b = numf_significand_bits(right);
    if (a > working || b > working - a) *exact = false;
    return numf_replace(left, numf_binary(*left, right, NUMF_MULTIPLY, working));
}

static numf_t *five_power(uint64_t exponent, size_t working, bool *exact)
{
    numf_t *power = numf_small(1, working), *factor = numf_small(5, working);
    bool ok = power && factor;
    *exact = true;
    while (ok && exponent) {
        if ((exponent & 1) && !power_product(&power, factor, working, exact)) { ok = false; break; }
        exponent >>= 1;
        if (exponent && !power_product(&factor, factor, working, exact)) { ok = false; break; }
    }
    numf_free(factor);
    if (!ok) { numf_free(power); return NULL; }
    return power;
}

/* Since5^3<2^7, the bound determines the complete factor size. A factor through4096 bits also
 * stays small when the requested output is short: borrowed integer words then avoid a sequence
 * of rounded floating squares. Wider factors retain the existing precision-sized admission. */
static int exact_factor(const decimal_request_t *request, size_t working, numf_t **result)
{
    unsigned __int128 bound = (7 * (unsigned __int128)request->magnitude + 2) / 3 + 1;
    if (request->named || (bound > working && bound > 4096)) return 0;
    uint64_t word = request->magnitude;
    number_t index = num_integer_from_words(&word, 1, false), five = num_create_from_long(5);
    number_t power = num_is_valid(index) ? num_pow(five, index) : (number_t){0};
    number_integer_view_t factor;
    numf_view_t source;
    numf_t *answer = NULL;
    if (num_is_valid(power) && num_integer_borrow(&power, &factor) && numf_borrow(request->source, &source)) {
        __int128 scale = (__int128)source.scale + request->exponent;
        if (scale < INT64_MIN || scale > INT64_MAX) errno = EOVERFLOW;
        else {
            source.scale = (int64_t)scale;
            numf_view_t divisor = {.words = factor.words, .count = factor.count, .precision = (size_t)bound};
            answer = persistent(numf_binary_views(&source, &divisor,
                request->exponent < 0 ? NUMF_DIVIDE : NUMF_MULTIPLY, request->precision));
        }
    }
    num_destroy(&index); num_destroy(&five); num_destroy(&power);
    if (!answer) return -1;
    *result = answer;
    return 1;
}

/* At most log2(n) squares produce a relative error below16*n working ulps. Capturing a named
 * source32 bits wider and the final quotient/product fit another factor four. Exact factors with
 * ordinary inputs instead enter one final exact-word operation, including every halfway case. */
static void *decimal_evaluate(void *context)
{
    const decimal_request_t *request = context;
    unsigned exponent_bits = word_bits(request->magnitude);
    size_t guard = exponent_bits + 16;
    for (;;) {
        if (request->precision > SIZE_MAX - 32 || guard > SIZE_MAX - request->precision - 32) {
            errno = EOVERFLOW;
            return NULL;
        }
        size_t working = request->precision + guard;
        if (!num_precision_valid(working + 32)) { errno = EOVERFLOW; return NULL; }
        numf_t *exact_answer = NULL;
        int exact_status = exact_factor(request, working, &exact_answer);
        if (exact_status) return exact_answer;
        numf_view_t source;
        bool captured = numf_borrow_prec(request->source, working + 32, &source);
        bool exact = request->word != 0;
        numf_t *factor = captured && !request->word ? five_power(request->magnitude, working, &exact) : NULL;
        numf_t *answer = NULL, *rounded = NULL;
        int status = -1;
        if (captured && (request->word || factor)) {
            numf_view_t a = source, b;
            if (request->word || numf_borrow(factor, &b)) {
                __int128 scale = (__int128)a.scale + request->exponent;
                if (a.count && (scale < INT64_MIN || scale > INT64_MAX)) errno = EOVERFLOW;
                else {
                    a.scale = a.count ? (int64_t)scale : 0;
                    size_t target = exact && !request->named ? request->precision : working;
                    answer = request->word ? word_product(&source, request->word, request->exponent, target) :
                        numf_binary_views(&a, &b, request->exponent < 0 ? NUMF_DIVIDE : NUMF_MULTIPLY, target);
                    if (answer && exact && !request->named) {
                        rounded = persistent(answer);
                        answer = NULL;
                        status = rounded ? 1 : -1;
                    } else if (answer) status = numf_round_absolute_persistent(answer,
                        numf_top(answer) - working + (request->word ? 3 : exponent_bits + 6),
                        request->precision, &rounded);
                }
            }
        }
        numf_free(factor); numf_free(answer);
        if (status > 0) return rounded;
        if (status < 0) return NULL;
        if (guard > 65536 || guard > SIZE_MAX / 2) { errno = ERANGE; return NULL; }
        guard *= 2;
    }
}

/* Power-of-two inputs only translate a pre-rounded factor's binary exponent. Other native inputs
 * require an exactly representable decimal factor and nearest-even arithmetic for a single rounding. */
bool numf_decimal_native_result(const numf_view_t *source, int64_t exponent, size_t precision, double *result)
{
    /* Independently rounded hexadecimal literals retain every binary64 significand bit. */
    static const double native_powers[] = {
        [ 0] = 0x1p+0,
        [ 1] = 0x1.4p+3,
        [ 2] = 0x1.9p+6,
        [ 3] = 0x1.f4p+9,
        [ 4] = 0x1.388p+13,
        [ 5] = 0x1.86ap+16,
        [ 6] = 0x1.e848p+19,
        [ 7] = 0x1.312dp+23,
        [ 8] = 0x1.7d784p+26,
        [ 9] = 0x1.dcd65p+29,
        [10] = 0x1.2a05f2p+33,
        [11] = 0x1.74876e8p+36,
        [12] = 0x1.d1a94a2p+39,
        [13] = 0x1.2309ce54p+43,
        [14] = 0x1.6bcc41e9p+46,
        [15] = 0x1.c6bf52634p+49,
        [16] = 0x1.1c37937e08p+53,
        [17] = 0x1.6345785d8ap+56,
        [18] = 0x1.bc16d674ec8p+59,
        [19] = 0x1.158e460913dp+63,
        [20] = 0x1.5af1d78b58c4p+66,
        [21] = 0x1.b1ae4d6e2ef5p+69,
        [22] = 0x1.0f0cf064dd592p+73,
        [23] = 0x1.52d02c7e14af6p+76,
        [24] = 0x1.a784379d99db4p+79,
        [25] = 0x1.08b2a2c280291p+83,
        [26] = 0x1.4adf4b7320335p+86,
        [27] = 0x1.9d971e4fe8402p+89,
        [28] = 0x1.027e72f1f1281p+93,
        [29] = 0x1.431e0fae6d721p+96,
        [30] = 0x1.93e5939a08ceap+99,
        [31] = 0x1.f8def8808b024p+102,
        [32] = 0x1.3b8b5b5056e17p+106,
        [33] = 0x1.8a6e32246c99cp+109,
        [34] = 0x1.ed09bead87c03p+112,
        [35] = 0x1.3426172c74d82p+116,
        [36] = 0x1.812f9cf7920e3p+119,
        [37] = 0x1.e17b84357691bp+122,
        [38] = 0x1.2ced32a16a1b1p+126,
        [39] = 0x1.78287f49c4a1dp+129,
        [40] = 0x1.d6329f1c35ca5p+132,
        [41] = 0x1.25dfa371a19e7p+136,
        [42] = 0x1.6f578c4e0a061p+139,
        [43] = 0x1.cb2d6f618c879p+142,
        [44] = 0x1.1efc659cf7d4cp+146,
        [45] = 0x1.66bb7f0435c9ep+149,
        [46] = 0x1.c06a5ec5433c6p+152,
        [47] = 0x1.18427b3b4a05cp+156,
        [48] = 0x1.5e531a0a1c873p+159,
        [49] = 0x1.b5e7e08ca3a8fp+162,
        [50] = 0x1.11b0ec57e649ap+166,
        [51] = 0x1.561d276ddfdcp+169,
        [52] = 0x1.aba4714957d3p+172,
        [53] = 0x1.0b46c6cdd6e3ep+176,
        [54] = 0x1.4e1878814c9cep+179,
        [55] = 0x1.a19e96a19fc41p+182,
    };
    static const double native_inverse[] = {
        [ 0] = 0x1p+0,
        [ 1] = 0x1.999999999999ap-4,
        [ 2] = 0x1.47ae147ae147bp-7,
        [ 3] = 0x1.0624dd2f1a9fcp-10,
        [ 4] = 0x1.a36e2eb1c432dp-14,
        [ 5] = 0x1.4f8b588e368f1p-17,
        [ 6] = 0x1.0c6f7a0b5ed8dp-20,
        [ 7] = 0x1.ad7f29abcaf48p-24,
        [ 8] = 0x1.5798ee2308c3ap-27,
        [ 9] = 0x1.12e0be826d695p-30,
        [10] = 0x1.b7cdfd9d7bdbbp-34,
        [11] = 0x1.5fd7fe1796495p-37,
        [12] = 0x1.19799812dea11p-40,
        [13] = 0x1.c25c268497682p-44,
        [14] = 0x1.6849b86a12b9bp-47,
        [15] = 0x1.203af9ee75616p-50,
        [16] = 0x1.cd2b297d889bcp-54,
        [17] = 0x1.70ef54646d497p-57,
        [18] = 0x1.2725dd1d243acp-60,
        [19] = 0x1.d83c94fb6d2acp-64,
        [20] = 0x1.79ca10c924223p-67,
        [21] = 0x1.2e3b40a0e9b4fp-70,
        [22] = 0x1.e392010175ee6p-74,
        [23] = 0x1.82db34012b251p-77,
        [24] = 0x1.357c299a88ea7p-80,
        [25] = 0x1.ef2d0f5da7dd9p-84,
        [26] = 0x1.8c240c4aecb14p-87,
        [27] = 0x1.3ce9a36f23c1p-90,
        [28] = 0x1.fb0f6be506019p-94,
        [29] = 0x1.95a5efea6b347p-97,
        [30] = 0x1.4484bfeebc2ap-100,
        [31] = 0x1.039d66589688p-103,
        [32] = 0x1.9f623d5a8a733p-107,
        [33] = 0x1.4c4e977ba1f5cp-110,
        [34] = 0x1.09d8792fb4c49p-113,
        [35] = 0x1.a95a5b7f87a0fp-117,
        [36] = 0x1.54484932d2e72p-120,
        [37] = 0x1.1039d428a8b8fp-123,
        [38] = 0x1.b38fb9daa78e4p-127,
        [39] = 0x1.5c72fb1552d83p-130,
        [40] = 0x1.16c262777579cp-133,
        [41] = 0x1.be03d0bf225c7p-137,
        [42] = 0x1.64cfda3281e39p-140,
        [43] = 0x1.1d7314f534b61p-143,
        [44] = 0x1.c8b8218854567p-147,
        [45] = 0x1.6d601ad376ab9p-150,
        [46] = 0x1.244ce242c5561p-153,
        [47] = 0x1.d3ae36d13bbcep-157,
        [48] = 0x1.7624f8a762fd8p-160,
        [49] = 0x1.2b50c6ec4f313p-163,
        [50] = 0x1.dee7a4ad4b81fp-167,
        [51] = 0x1.7f1fb6f10934cp-170,
        [52] = 0x1.327fc58da0f7p-173,
        [53] = 0x1.ea6608e29b24dp-177,
        [54] = 0x1.8851a0b548ea4p-180,
        [55] = 0x1.39dae6f76d883p-183,
    };
    uint64_t magnitude = exponent < 0 ? 0u - (uint64_t)exponent : (uint64_t)exponent;
    if (precision != 53 || magnitude > 55 || source->count != 1 || source->precision > 53) return false;
    if (source->words[0] == 1) {
        union { double value; uint64_t bits; } factor = {
            .value = exponent < 0 ? native_inverse[magnitude] : native_powers[magnitude]
        };
        __int128 shifted = (__int128)((factor.bits >> 52) & 2047) + source->scale;
        if (shifted > 0 && shifted < 2047) {
            factor.bits = (factor.bits & UINT64_C(0x000fffffffffffff)) |
                          (uint64_t)shifted << 52 | (uint64_t)source->negative << 63;
            *result = factor.value;
            return true;
        }
    }
    if (FLT_EVAL_METHOD != 0 || magnitude > 22) return false;
    __int128 top = (__int128)source->scale + 64 - __builtin_clzll(source->words[0]);
    if (top < -800 || top > 800 || fegetround() != FE_TONEAREST) return false;
    double factor = native_powers[magnitude];
    double value = numf_word_to_double(source->words[0], source->scale, source->negative);
    *result = exponent < 0 ? value / factor : value * factor;
    return true;
}

/* The concrete dispatcher selects precision; original ordinary dyadics and growing names stay distinct. */
numf_t *numf_scaled_decimal(const numf_t *source, int64_t exponent, size_t precision)
{
    if (!source || !precision || (precision > 65536 && !num_precision_valid(precision))) {
        errno = EINVAL;
        return NULL;
    }
    if (!exponent) return numf_with_precision(source, precision);
    uint64_t magnitude = exponent < 0 ? 0u - (uint64_t)exponent : (uint64_t)exponent;
    bool named = numf_is_named(source);
    static const uint64_t powers[] = {
        [ 0] = 1,
        [ 1] = 5,
        [ 2] = 25,
        [ 3] = 125,
        [ 4] = 625,
        [ 5] = 3125,
        [ 6] = 15625,
        [ 7] = 78125,
        [ 8] = 390625,
        [ 9] = 1953125,
        [10] = 9765625,
        [11] = 48828125,
        [12] = 244140625,
        [13] = 1220703125,
        [14] = 6103515625,
        [15] = 30517578125,
        [16] = 152587890625,
        [17] = 762939453125,
        [18] = 3814697265625,
        [19] = 19073486328125,
        [20] = 95367431640625,
        [21] = 476837158203125,
        [22] = 2384185791015625,
        [23] = 11920928955078125,
        [24] = 59604644775390625,
        [25] = 298023223876953125,
        [26] = 1490116119384765625,
        [27] = 7450580596923828125,
    };
    if (!named && (magnitude < sizeof(powers) / sizeof(*powers) || (precision == 53 && magnitude <= 55))) {
        numf_view_t a;
        if (!numf_borrow(source, &a)) return NULL;
        if (!a.count) return numf_with_precision(source, precision);
        double native;
        /* Wider factors admit only binary powers; avoid calling a helper certain to decline. */
        bool native_candidate = precision == 53 && (magnitude <= 22 || (a.count == 1 && a.words[0] == 1));
        if (native_candidate && numf_decimal_native_result(&a, exponent, precision, &native))
            return numf_capture_native_rounded(native, precision);
        if (magnitude < sizeof(powers) / sizeof(*powers))
            return word_product(&a, powers[magnitude], exponent, precision);
    }
    if (!named && numf_top(source) == INT64_MIN) return numf_with_precision(source, precision);
    decimal_request_t request = {source, magnitude, exponent, precision, named,
        magnitude < sizeof(powers) / sizeof(*powers) ? powers[magnitude] : 0};
    /* A few live significands and their recycled buckets need precision-sized storage, rather
     * than touching a half-megabyte stack region for a short decimal power. Heap fallback keeps
     * this a scratch preference, never a numerical range or precision limit. */
    size_t capacity = precision <= 8 * (512u * 1024u - 6144u) / 16 ?
        6144u + (precision + 7) / 8 * 16 : 512u * 1024u;
    return numf_workspace_run_sized(decimal_evaluate, &request, capacity);
}
