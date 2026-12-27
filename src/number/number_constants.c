/**
 * @file number_constants.c
 * @brief Shared constant identities, compact perfect-hash names and independent precision snapshots.
 *
 * Concrete numerical modules own permanent read-only descriptors. This facade never reference-counts
 * them: ordinary clones alias the same descriptor, destruction discards only the local handle and
 * numerical scopes never adopt a shared root. Explicit materialisation creates an ordinary owner.
 * Canonical names and aliases follow Number's catalogue; all lookup slots are occupied and checked.
 */
#include <errno.h>
#include <string.h>
#include <strings.h>

#include "number-t.h"
#define MARS_SHARED_NUMBER_INTERNAL_ACCESS
#include "number_internal.h"
#define MARS_NUMBER_DISPLAY_INTERNAL_ACCESS
#include "number_display.h"
#define MARS_NUMBER_DISPATCH_INTERNAL_ACCESS
#include "number_dispatch.h"
#define MARS_NUMBER_CONSTANTS_INTERNAL_ACCESS
#include "number_constants.h"
#define MARS_NUMBER_COMPLEX_INTERNAL_ACCESS
#include "number_complex.h"
#define MARS_NUMBER_NUMERIC_INTERNAL_ACCESS
#include "number_numeric.h"

static const number_t *const constants[NUM_CONST_COUNT] = {
    [NUM_CONST_ZERO]                   = &NUM_ZERO,
    [NUM_CONST_ONE]                    = &NUM_ONE,
    [NUM_CONST_NEG_ONE]                = &NUM_NEG_ONE,
    [NUM_CONST_HALF]                   = &NUM_HALF,
    [NUM_CONST_ONE_AND_HALF]           = &NUM_ONE_AND_HALF,
    [NUM_CONST_ONE_THIRD]              = &NUM_ONE_THIRD,
    [NUM_CONST_QUARTER]                = &NUM_QUARTER,
    [NUM_CONST_ONE_SIXTH]              = &NUM_ONE_SIXTH,
    [NUM_CONST_ONE_EIGHTH]             = &NUM_ONE_EIGHTH,
    [NUM_CONST_ONE_TENTH]              = &NUM_ONE_TENTH,
    [NUM_CONST_TWO]                    = &NUM_TWO,
    [NUM_CONST_TEN]                    = &NUM_TEN,
    [NUM_CONST_PI]                     = &NUM_PI,
    [NUM_CONST_LN2]                    = &NUM_LN2,
    [NUM_CONST_LN10]                   = &NUM_LN10,
    [NUM_CONST_E]                      = &NUM_E,
    [NUM_CONST_2PI]                    = &NUM_2PI,
    [NUM_CONST_PI_2]                   = &NUM_PI_2,
    [NUM_CONST_NEG_PI_2]               = &NUM_NEG_PI_2,
    [NUM_CONST_PI_4]                   = &NUM_PI_4,
    [NUM_CONST_3PI_4]                  = &NUM_3PI_4,
    [NUM_CONST_PI_6]                   = &NUM_PI_6,
    [NUM_CONST_PI_3]                   = &NUM_PI_3,
    [NUM_CONST_2_PI]                   = &NUM_2_PI,
    [NUM_CONST_INV_E]                  = &NUM_INV_E,
    [NUM_CONST_NEG_INV_E]              = &NUM_NEG_INV_E,
    [NUM_CONST_INVLN2]                 = &NUM_INVLN2,
    [NUM_CONST_EULER_MASCHERONI]       = &NUM_EULER_MASCHERONI,
    [NUM_CONST_PHI]                    = &NUM_PHI,
    [NUM_CONST_CATALAN]                = &NUM_CATALAN,
    [NUM_CONST_APERY]                  = &NUM_APERY,
    [NUM_CONST_SQRT_HALF]              = &NUM_SQRT_HALF,
    [NUM_CONST_SQRT2]                  = &NUM_SQRT2,
    [NUM_CONST_SQRT3]                  = &NUM_SQRT3,
    [NUM_CONST_SQRT2_OVER_TWO]         = &NUM_SQRT2_OVER_TWO,
    [NUM_CONST_SQRT3_OVER_TWO]         = &NUM_SQRT3_OVER_TWO,
    [NUM_CONST_SQRT_2PI]               = &NUM_SQRT_2PI,
    [NUM_CONST_SQRT_PI]                = &NUM_SQRT_PI,
    [NUM_CONST_SQRT_PI_OVER_TWO]       = &NUM_SQRT_PI_OVER_TWO,
    [NUM_CONST_SQRT1ONPI]              = &NUM_SQRT1ONPI,
    [NUM_CONST_2_SQRTPI]               = &NUM_2_SQRTPI,
    [NUM_CONST_NEG_TWO_OVER_SQRT_PI]   = &NUM_NEG_TWO_OVER_SQRT_PI,
    [NUM_CONST_INV_SQRT_2PI]           = &NUM_INV_SQRT_2PI,
    [NUM_CONST_LOG_SQRT_2PI]           = &NUM_LOG_SQRT_2PI,
    [NUM_CONST_LN_2PI]                 = &NUM_LN_2PI,
    [NUM_CONST_PI_SQUARED]             = &NUM_PI_SQUARED,
    [NUM_CONST_2PI_CUBED]              = &NUM_2PI_CUBED,
    [NUM_CONST_I]                      = &NUM_I,
    [NUM_CONST_NEG_I]                  = &NUM_NEG_I,
    [NUM_CONST_SPEED_OF_LIGHT]         = &NUM_SPEED_OF_LIGHT,
    [NUM_CONST_ELEMENTARY_CHARGE]      = &NUM_ELEMENTARY_CHARGE,
    [NUM_CONST_PLANCK]                 = &NUM_PLANCK,
    [NUM_CONST_BOLTZMANN]              = &NUM_BOLTZMANN,
    [NUM_CONST_AVOGADRO]               = &NUM_AVOGADRO,
    [NUM_CONST_STANDARD_GRAVITY]       = &NUM_STANDARD_GRAVITY,
    [NUM_CONST_ASTRONOMICAL_UNIT]      = &NUM_ASTRONOMICAL_UNIT,
    [NUM_CONST_JULIAN_YEAR]            = &NUM_JULIAN_YEAR,
    [NUM_CONST_NAN]                    = &NUM_NAN,
    [NUM_CONST_INF]                    = &NUM_INF,
    [NUM_CONST_NEG_INF]                = &NUM_NINF,
};

static const char *const canonical_names[NUM_CONST_COUNT] = {
    [NUM_CONST_ZERO]                   = "0",
    [NUM_CONST_ONE]                    = "1",
    [NUM_CONST_NEG_ONE]                = "-1",
    [NUM_CONST_HALF]                   = "1/2",
    [NUM_CONST_ONE_AND_HALF]           = "3/2",
    [NUM_CONST_ONE_THIRD]              = "1/3",
    [NUM_CONST_QUARTER]                = "1/4",
    [NUM_CONST_ONE_SIXTH]              = "1/6",
    [NUM_CONST_ONE_EIGHTH]             = "1/8",
    [NUM_CONST_ONE_TENTH]              = "1/10",
    [NUM_CONST_TWO]                    = "2",
    [NUM_CONST_TEN]                    = "10",
    [NUM_CONST_PI]                     = "π",
    [NUM_CONST_LN2]                    = "ln(2)",
    [NUM_CONST_LN10]                   = "ln(10)",
    [NUM_CONST_E]                      = "e",
    [NUM_CONST_2PI]                    = "2π",
    [NUM_CONST_PI_2]                   = "π/2",
    [NUM_CONST_NEG_PI_2]               = "-π/2",
    [NUM_CONST_PI_4]                   = "π/4",
    [NUM_CONST_3PI_4]                  = "3π/4",
    [NUM_CONST_PI_6]                   = "π/6",
    [NUM_CONST_PI_3]                   = "π/3",
    [NUM_CONST_2_PI]                   = "2/π",
    [NUM_CONST_INV_E]                  = "1/e",
    [NUM_CONST_NEG_INV_E]              = "-1/e",
    [NUM_CONST_INVLN2]                 = "1/ln(2)",
    [NUM_CONST_EULER_MASCHERONI]       = "γ",
    [NUM_CONST_PHI]                    = "φ",
    [NUM_CONST_CATALAN]                = "G",
    [NUM_CONST_APERY]                  = "ζ(3)",
    [NUM_CONST_SQRT_HALF]              = "√(1/2)",
    [NUM_CONST_SQRT2]                  = "√2",
    [NUM_CONST_SQRT3]                  = "√3",
    [NUM_CONST_SQRT2_OVER_TWO]         = "√2/2",
    [NUM_CONST_SQRT3_OVER_TWO]         = "√3/2",
    [NUM_CONST_SQRT_2PI]               = "√(2π)",
    [NUM_CONST_SQRT_PI]                = "√π",
    [NUM_CONST_SQRT_PI_OVER_TWO]       = "√(π/2)",
    [NUM_CONST_SQRT1ONPI]              = "1/√π",
    [NUM_CONST_2_SQRTPI]               = "2/√π",
    [NUM_CONST_NEG_TWO_OVER_SQRT_PI]   = "-2/√π",
    [NUM_CONST_INV_SQRT_2PI]           = "1/√(2π)",
    [NUM_CONST_LOG_SQRT_2PI]           = "log(√(2π))",
    [NUM_CONST_LN_2PI]                 = "ln(2π)",
    [NUM_CONST_PI_SQUARED]             = "π²",
    [NUM_CONST_2PI_CUBED]              = "(2π)³",
    [NUM_CONST_I]                      = "i",
    [NUM_CONST_NEG_I]                  = "-i",
    [NUM_CONST_SPEED_OF_LIGHT]         = "speed_of_light",
    [NUM_CONST_ELEMENTARY_CHARGE]      = "elementary_charge",
    [NUM_CONST_PLANCK]                 = "planck",
    [NUM_CONST_BOLTZMANN]              = "boltzmann",
    [NUM_CONST_AVOGADRO]               = "avogadro",
    [NUM_CONST_STANDARD_GRAVITY]       = "standard_gravity",
    [NUM_CONST_ASTRONOMICAL_UNIT]      = "astronomical_unit",
    [NUM_CONST_JULIAN_YEAR]            = "julian_year",
    [NUM_CONST_NAN]                    = "nan",
    [NUM_CONST_INF]                    = "inf",
    [NUM_CONST_NEG_INF]                = "-inf",
};

typedef struct {
    const char *name;
    num_constant_id_t identity;
} constant_name_t;

enum { CONSTANT_NAME_COUNT = 132 };

/* First hash selects a bucket; positive displacements select its collision-free second hash.
 * Negative displacements encode singleton slots. The final string check rejects unknown names. */
static const int16_t displacements[CONSTANT_NAME_COUNT] = {
       -1,    -3,     2,     1,     0,     0,     0,     0,     1,     2,     0,     0,
        1,    -5,     2,    -6,     0,   -13,     0,     0,   -14,   -15,     4,   -16,
      -24,     2,   -28,   -29,     8,   -30,     0,     0,     1,   -51,   -52,   -54,
      -55,     1,     0,   -56,     0,   -57,     0,     3,     1,     0,     0,     1,
      -58,     0,     3,   -62,     0,     0,   -64,     0,     0,     0,     7,   -67,
        0,     0,   -68,   -69,     3,     0,   -70,     0,     0,     0,   -74,   -76,
        0,     0,     0,     5,     0,     0,   -77,     2,   -78,   -79,   -80,     0,
      -83,     3,   -86,   -87,   -88,   -90,     3,     1,     0,   -93,     0,   -95,
        4,   -96,   -99,  -102,     0,     6,     1,  -104,     2,     2,  -106,     0,
     -109,     4,  -115,     0,  -120,     0,     0,     0,  -123,     0,     7,     1,
        0,     0,     0,  -125,  -131,     1,     2,    16,     2,     0,     1,     0,
};

static const constant_name_t names[CONSTANT_NAME_COUNT] = {
    [  0] = {"e", NUM_CONST_E},
    [  1] = {"2/sqrt(@pi)", NUM_CONST_2_SQRTPI},
    [  2] = {"1/sqrt_2pi", NUM_CONST_INV_SQRT_2PI},
    [  3] = {"(2*pi)^3", NUM_CONST_2PI_CUBED},
    [  4] = {"speed_of_light", NUM_CONST_SPEED_OF_LIGHT},
    [  5] = {"pi/4", NUM_CONST_PI_4},
    [  6] = {"sqrt3", NUM_CONST_SQRT3},
    [  7] = {"-@pi/2", NUM_CONST_NEG_PI_2},
    [  8] = {"sqrt_pi_over_two", NUM_CONST_SQRT_PI_OVER_TWO},
    [  9] = {"2/π", NUM_CONST_2_PI},
    [ 10] = {"1/8", NUM_CONST_ONE_EIGHTH},
    [ 11] = {"sqrt3/2", NUM_CONST_SQRT3_OVER_TWO},
    [ 12] = {"pi/2", NUM_CONST_PI_2},
    [ 13] = {"sqrt(1/2)", NUM_CONST_SQRT_HALF},
    [ 14] = {"ln(2)", NUM_CONST_LN2},
    [ 15] = {"sqrt(3)", NUM_CONST_SQRT3},
    [ 16] = {"-π/2", NUM_CONST_NEG_PI_2},
    [ 17] = {"2/@pi", NUM_CONST_2_PI},
    [ 18] = {"1/6", NUM_CONST_ONE_SIXTH},
    [ 19] = {"@pi/4", NUM_CONST_PI_4},
    [ 20] = {"√2", NUM_CONST_SQRT2},
    [ 21] = {"-i", NUM_CONST_NEG_I},
    [ 22] = {"10", NUM_CONST_TEN},
    [ 23] = {"π/4", NUM_CONST_PI_4},
    [ 24] = {"pi^2", NUM_CONST_PI_SQUARED},
    [ 25] = {"(2pi)^3", NUM_CONST_2PI_CUBED},
    [ 26] = {"2/sqrt_pi", NUM_CONST_2_SQRTPI},
    [ 27] = {"ln10", NUM_CONST_LN10},
    [ 28] = {"1/3", NUM_CONST_ONE_THIRD},
    [ 29] = {"julian_year", NUM_CONST_JULIAN_YEAR},
    [ 30] = {"π/3", NUM_CONST_PI_3},
    [ 31] = {"-1/e", NUM_CONST_NEG_INV_E},
    [ 32] = {"2@pi", NUM_CONST_2PI},
    [ 33] = {"log(sqrt(2*pi))", NUM_CONST_LOG_SQRT_2PI},
    [ 34] = {"1/ln(2)", NUM_CONST_INVLN2},
    [ 35] = {"log(sqrt(2pi))", NUM_CONST_LOG_SQRT_2PI},
    [ 36] = {"pi", NUM_CONST_PI},
    [ 37] = {"π", NUM_CONST_PI},
    [ 38] = {"@pi/3", NUM_CONST_PI_3},
    [ 39] = {"2*pi", NUM_CONST_2PI},
    [ 40] = {"sqrt(2*pi)", NUM_CONST_SQRT_2PI},
    [ 41] = {"ln2", NUM_CONST_LN2},
    [ 42] = {"sqrt(pi/2)", NUM_CONST_SQRT_PI_OVER_TWO},
    [ 43] = {"-2/sqrt_pi", NUM_CONST_NEG_TWO_OVER_SQRT_PI},
    [ 44] = {"sqrt(2)/2", NUM_CONST_SQRT2_OVER_TWO},
    [ 45] = {"@gamma", NUM_CONST_EULER_MASCHERONI},
    [ 46] = {"pi/6", NUM_CONST_PI_6},
    [ 47] = {"(2π)³", NUM_CONST_2PI_CUBED},
    [ 48] = {"2pi", NUM_CONST_2PI},
    [ 49] = {"log(sqrt_2pi)", NUM_CONST_LOG_SQRT_2PI},
    [ 50] = {"ln(2@pi)", NUM_CONST_LN_2PI},
    [ 51] = {"3pi/4", NUM_CONST_3PI_4},
    [ 52] = {"√π", NUM_CONST_SQRT_PI},
    [ 53] = {"1/sqrt(2*pi)", NUM_CONST_INV_SQRT_2PI},
    [ 54] = {"catalan", NUM_CONST_CATALAN},
    [ 55] = {"ζ(3)", NUM_CONST_APERY},
    [ 56] = {"ln(2π)", NUM_CONST_LN_2PI},
    [ 57] = {"√2/2", NUM_CONST_SQRT2_OVER_TWO},
    [ 58] = {"i", NUM_CONST_I},
    [ 59] = {"1/ln2", NUM_CONST_INVLN2},
    [ 60] = {"sqrt_half", NUM_CONST_SQRT_HALF},
    [ 61] = {"sqrt(3)/2", NUM_CONST_SQRT3_OVER_TWO},
    [ 62] = {"sqrt_2pi", NUM_CONST_SQRT_2PI},
    [ 63] = {"√(2π)", NUM_CONST_SQRT_2PI},
    [ 64] = {"log(√(2π))", NUM_CONST_LOG_SQRT_2PI},
    [ 65] = {"√(1/2)", NUM_CONST_SQRT_HALF},
    [ 66] = {"ln(2*pi)", NUM_CONST_LN_2PI},
    [ 67] = {"apery", NUM_CONST_APERY},
    [ 68] = {"gamma", NUM_CONST_EULER_MASCHERONI},
    [ 69] = {"sqrt2/2", NUM_CONST_SQRT2_OVER_TWO},
    [ 70] = {"standard_gravity", NUM_CONST_STANDARD_GRAVITY},
    [ 71] = {"1/sqrt(2@pi)", NUM_CONST_INV_SQRT_2PI},
    [ 72] = {"phi", NUM_CONST_PHI},
    [ 73] = {"1/√π", NUM_CONST_SQRT1ONPI},
    [ 74] = {"elementary_charge", NUM_CONST_ELEMENTARY_CHARGE},
    [ 75] = {"sqrt2", NUM_CONST_SQRT2},
    [ 76] = {"π/6", NUM_CONST_PI_6},
    [ 77] = {"1/e", NUM_CONST_INV_E},
    [ 78] = {"@phi", NUM_CONST_PHI},
    [ 79] = {"2/pi", NUM_CONST_2_PI},
    [ 80] = {"1/10", NUM_CONST_ONE_TENTH},
    [ 81] = {"γ", NUM_CONST_EULER_MASCHERONI},
    [ 82] = {"@pi^2", NUM_CONST_PI_SQUARED},
    [ 83] = {"astronomical_unit", NUM_CONST_ASTRONOMICAL_UNIT},
    [ 84] = {"(2@pi)^3", NUM_CONST_2PI_CUBED},
    [ 85] = {"boltzmann", NUM_CONST_BOLTZMANN},
    [ 86] = {"sqrt_pi", NUM_CONST_SQRT_PI},
    [ 87] = {"3/2", NUM_CONST_ONE_AND_HALF},
    [ 88] = {"1/2", NUM_CONST_HALF},
    [ 89] = {"2", NUM_CONST_TWO},
    [ 90] = {"3@pi/4", NUM_CONST_3PI_4},
    [ 91] = {"1/√(2π)", NUM_CONST_INV_SQRT_2PI},
    [ 92] = {"sqrt(@pi)", NUM_CONST_SQRT_PI},
    [ 93] = {"pi/3", NUM_CONST_PI_3},
    [ 94] = {"1/sqrt(@pi)", NUM_CONST_SQRT1ONPI},
    [ 95] = {"invln2", NUM_CONST_INVLN2},
    [ 96] = {"3*pi/4", NUM_CONST_3PI_4},
    [ 97] = {"@pi/2", NUM_CONST_PI_2},
    [ 98] = {"-1", NUM_CONST_NEG_ONE},
    [ 99] = {"G", NUM_CONST_CATALAN},
    [100] = {"-2/sqrt(@pi)", NUM_CONST_NEG_TWO_OVER_SQRT_PI},
    [101] = {"1/sqrt(2pi)", NUM_CONST_INV_SQRT_2PI},
    [102] = {"√(π/2)", NUM_CONST_SQRT_PI_OVER_TWO},
    [103] = {"avogadro", NUM_CONST_AVOGADRO},
    [104] = {"sqrt(pi)", NUM_CONST_SQRT_PI},
    [105] = {"sqrt(2@pi)", NUM_CONST_SQRT_2PI},
    [106] = {"-2/√π", NUM_CONST_NEG_TWO_OVER_SQRT_PI},
    [107] = {"√3/2", NUM_CONST_SQRT3_OVER_TWO},
    [108] = {"sqrt(2pi)", NUM_CONST_SQRT_2PI},
    [109] = {"-pi/2", NUM_CONST_NEG_PI_2},
    [110] = {"ln(10)", NUM_CONST_LN10},
    [111] = {"π/2", NUM_CONST_PI_2},
    [112] = {"ln(2pi)", NUM_CONST_LN_2PI},
    [113] = {"1/4", NUM_CONST_QUARTER},
    [114] = {"1/sqrt_pi", NUM_CONST_SQRT1ONPI},
    [115] = {"0", NUM_CONST_ZERO},
    [116] = {"2/sqrt(pi)", NUM_CONST_2_SQRTPI},
    [117] = {"@pi/6", NUM_CONST_PI_6},
    [118] = {"planck", NUM_CONST_PLANCK},
    [119] = {"3π/4", NUM_CONST_3PI_4},
    [120] = {"-2/sqrt(pi)", NUM_CONST_NEG_TWO_OVER_SQRT_PI},
    [121] = {"φ", NUM_CONST_PHI},
    [122] = {"2/√π", NUM_CONST_2_SQRTPI},
    [123] = {"√3", NUM_CONST_SQRT3},
    [124] = {"log(sqrt(2@pi))", NUM_CONST_LOG_SQRT_2PI},
    [125] = {"1/sqrt(pi)", NUM_CONST_SQRT1ONPI},
    [126] = {"@pi", NUM_CONST_PI},
    [127] = {"1", NUM_CONST_ONE},
    [128] = {"sqrt(@pi/2)", NUM_CONST_SQRT_PI_OVER_TWO},
    [129] = {"sqrt(2)", NUM_CONST_SQRT2},
    [130] = {"π²", NUM_CONST_PI_SQUARED},
    [131] = {"2π", NUM_CONST_2PI},
};

static uint32_t name_hash(const char *name, uint32_t seed)
{
    uint32_t hash = UINT32_C(2166136261) ^ seed;
    for (const unsigned char *p = (const unsigned char *)name; *p; ++p)
        hash = (hash ^ *p) * UINT32_C(16777619);
    return hash ^ (hash >> 16);
}

/* Return a permanent identity without forcing numerical digit generation. */
number_t num_constant_handle(num_constant_id_t identity)
{
    if (identity > NUM_CONST_NONE && identity < NUM_CONST_COUNT)
        return *constants[identity];
    errno = EINVAL;
    return (number_t){0};
}

/* Constant identity is explicit metadata, independent of numerical equality. */
bool num_is_immortal(number_t number)
{
    return num_immortal_handle(&number);
}

/* Ordinary values equal to constants never acquire a name merely through equality. */
const char *num_constant_name(number_t number)
{
    const number_backend_t *backend = num_backend_of(&number);
    if (!num_immortal_handle(&number) && backend && backend->kind == NUMBER_FLOAT)
        number = numf_immortal_handle(num_payload(&number));
    return num_immortal_handle(&number) && number.storage[1] < NUM_CONST_COUNT ?
        canonical_names[number.storage[1]] : NULL;
}

/* Lookup is constant-time in catalogue size, with no empty result slots or runtime allocation. */
bool num_constant_value(const char *name, number_t *out)
{
    if (!name || !out) {
        errno = EINVAL;
        return false;
    }
    if ((*name == '+' || *name == '-') && (name[1] == '+' || name[1] == '-')) {
        errno = EINVAL;
        return false;
    }
    /* Three bounded spellings form a fixed lexical production, separate from finite named constants. */
    const char *special = name + (*name == '-' || *name == '+');
    if (!strcasecmp(special, "nan")) { *out = NUM_NAN; return true; }
    if (!strcasecmp(special, "inf") || !strcasecmp(special, "infinity") || !strcmp(special, "∞")) {
        *out = *name == '-' ? NUM_NINF : NUM_INF;
        return true;
    }
    if (*name == '+') ++name;
    int displacement = displacements[name_hash(name, 0) % CONSTANT_NAME_COUNT];
    size_t slot = displacement < 0 ? (size_t)(-displacement - 1) :
        name_hash(name, (uint32_t)displacement) % CONSTANT_NAME_COUNT;
    if (strcmp(name, names[slot].name)) {
        errno = EINVAL;
        return false;
    }
    *out = *constants[names[slot].identity];
    return true;
}

/* Exact snapshots copy their concrete digits; finite named snapshots regenerate at the requested budget. */
number_t num_const_prec(number_t constant, size_t precision)
{
    if (!precision)
        precision = num_get_default_prec_bits();
    const number_backend_t *backend = num_backend_of(&constant);
    if (!backend || !num_precision_valid(precision)) {
        errno = EINVAL;
        return (number_t){0};
    }
    if (backend->kind == NUMBER_FLOAT || backend->kind == NUMBER_COMPLEX) {
        number_t result = backend->kind == NUMBER_FLOAT ?
            num_float_publish(numf_with_precision(num_payload(&constant), precision)) :
            num_complex_publish(numc_with_precision(num_payload(&constant), precision));
        return backend->clone == num_display_clone ? number_with_display(result, num_display_override(constant)) : result;
    }
    if (num_immortal_handle(&constant) && backend->exact) {
        number_t numerator = {0}, denominator = {0};
        if (!num_get_fraction_parts(constant, &numerator, &denominator))
            return (number_t){0};
        size_t top = num_bit_length(numerator), bottom = num_bit_length(denominator);
        bool exceeds = top > precision || bottom > precision - top;
        num_destroy(&numerator);
        num_destroy(&denominator);
        if (exceeds)
            return num_as_inexact_real_prec(constant, precision);
    }
    return backend->clone(constant);
}

/* Explicit default-precision materialisation never changes the shared descriptor. */
number_t num_const(number_t constant)
{
    return num_const_prec(constant, num_get_default_prec_bits());
}

/* Translate retained constant identities without numerical comparisons or a name scan. */
static const number_const_id_t shared_identities[NUM_CONST_COUNT] = {
    [NUM_CONST_ZERO                    ] = NUMBER_CONST_ZERO,
    [NUM_CONST_ONE                     ] = NUMBER_CONST_ONE,
    [NUM_CONST_NEG_ONE                 ] = NUMBER_CONST_NEG_ONE,
    [NUM_CONST_HALF                    ] = NUMBER_CONST_HALF,
    [NUM_CONST_ONE_AND_HALF            ] = NUMBER_CONST_ONE_AND_HALF,
    [NUM_CONST_ONE_THIRD               ] = NUMBER_CONST_ONE_THIRD,
    [NUM_CONST_QUARTER                 ] = NUMBER_CONST_QUARTER,
    [NUM_CONST_ONE_SIXTH               ] = NUMBER_CONST_ONE_SIXTH,
    [NUM_CONST_ONE_EIGHTH              ] = NUMBER_CONST_ONE_EIGHTH,
    [NUM_CONST_ONE_TENTH               ] = NUMBER_CONST_ONE_TENTH,
    [NUM_CONST_TWO                     ] = NUMBER_CONST_TWO,
    [NUM_CONST_TEN                     ] = NUMBER_CONST_TEN,
    [NUM_CONST_PI                      ] = NUMBER_CONST_PI,
    [NUM_CONST_2PI                     ] = NUMBER_CONST_2PI,
    [NUM_CONST_PI_2                    ] = NUMBER_CONST_PI_2,
    [NUM_CONST_NEG_PI_2                ] = NUMBER_CONST_NEG_PI_2,
    [NUM_CONST_PI_4                    ] = NUMBER_CONST_PI_4,
    [NUM_CONST_3PI_4                   ] = NUMBER_CONST_3PI_4,
    [NUM_CONST_PI_6                    ] = NUMBER_CONST_PI_6,
    [NUM_CONST_PI_3                    ] = NUMBER_CONST_PI_3,
    [NUM_CONST_2_PI                    ] = NUMBER_CONST_2_PI,
    [NUM_CONST_E                       ] = NUMBER_CONST_E,
    [NUM_CONST_INV_E                   ] = NUMBER_CONST_INV_E,
    [NUM_CONST_NEG_INV_E               ] = NUMBER_CONST_NEG_INV_E,
    [NUM_CONST_LN2                     ] = NUMBER_CONST_LN2,
    [NUM_CONST_LN10                    ] = NUMBER_CONST_LN10,
    [NUM_CONST_INVLN2                  ] = NUMBER_CONST_INVLN2,
    [NUM_CONST_EULER_MASCHERONI        ] = NUMBER_CONST_EULER_MASCHERONI,
    [NUM_CONST_PHI                     ] = NUMBER_CONST_PHI,
    [NUM_CONST_SQRT_HALF               ] = NUMBER_CONST_SQRT_HALF,
    [NUM_CONST_SQRT2                   ] = NUMBER_CONST_SQRT2,
    [NUM_CONST_SQRT3                   ] = NUMBER_CONST_SQRT3,
    [NUM_CONST_SQRT2_OVER_TWO          ] = NUMBER_CONST_SQRT2_OVER_TWO,
    [NUM_CONST_SQRT3_OVER_TWO          ] = NUMBER_CONST_SQRT3_OVER_TWO,
    [NUM_CONST_SQRT_2PI                ] = NUMBER_CONST_SQRT_2PI,
    [NUM_CONST_SQRT_PI                 ] = NUMBER_CONST_SQRT_PI,
    [NUM_CONST_SQRT_PI_OVER_TWO        ] = NUMBER_CONST_SQRT_PI_OVER_TWO,
    [NUM_CONST_SQRT1ONPI               ] = NUMBER_CONST_SQRT1ONPI,
    [NUM_CONST_2_SQRTPI                ] = NUMBER_CONST_2_SQRTPI,
    [NUM_CONST_NEG_TWO_OVER_SQRT_PI    ] = NUMBER_CONST_NEG_TWO_OVER_SQRT_PI,
    [NUM_CONST_INV_SQRT_2PI            ] = NUMBER_CONST_INV_SQRT_2PI,
    [NUM_CONST_LOG_SQRT_2PI            ] = NUMBER_CONST_LOG_SQRT_2PI,
    [NUM_CONST_LN_2PI                  ] = NUMBER_CONST_LN_2PI,
    [NUM_CONST_PI_SQUARED              ] = NUMBER_CONST_PI_SQUARED,
    [NUM_CONST_2PI_CUBED               ] = NUMBER_CONST_2PI_CUBED,
    [NUM_CONST_NAN                     ] = NUMBER_CONST_NAN,
    [NUM_CONST_INF                     ] = NUMBER_CONST_INF,
    [NUM_CONST_NEG_INF                 ] = NUMBER_CONST_NINF,
    [NUM_CONST_I                       ] = NUMBER_CONST_I,
    [NUM_CONST_NEG_I                   ] = NUMBER_CONST_NEG_I,
    [NUM_CONST_SPEED_OF_LIGHT          ] = NUMBER_CONST_SPEED_OF_LIGHT,
    [NUM_CONST_ELEMENTARY_CHARGE       ] = NUMBER_CONST_ELEMENTARY_CHARGE,
    [NUM_CONST_PLANCK                  ] = NUMBER_CONST_PLANCK,
    [NUM_CONST_BOLTZMANN               ] = NUMBER_CONST_BOLTZMANN,
    [NUM_CONST_AVOGADRO                ] = NUMBER_CONST_AVOGADRO,
    [NUM_CONST_STANDARD_GRAVITY        ] = NUMBER_CONST_STANDARD_GRAVITY,
    [NUM_CONST_ASTRONOMICAL_UNIT       ] = NUMBER_CONST_ASTRONOMICAL_UNIT,
    [NUM_CONST_JULIAN_YEAR             ] = NUMBER_CONST_JULIAN_YEAR,
    [NUM_CONST_CATALAN                 ] = NUMBER_CONST_CATALAN,
    [NUM_CONST_APERY                   ] = NUMBER_CONST_APERY,
};

/* Expose the original symbolic identity while keeping descriptor storage private. */
bool number_const_id_from_immortal(const number_t *number, number_const_id_t *id_out)
{
    if (!id_out)
        return false;
    *id_out = NUMBER_CONST_COUNT;
    if (!number)
        return false;
    number_t identity = *number;
    const number_backend_t *backend = num_backend_of(number);
    if (!num_immortal_handle(&identity) && backend && backend->kind == NUMBER_FLOAT)
        identity = numf_immortal_handle(num_payload(number));
    if (!num_immortal_handle(&identity) || identity.storage[1] <= NUM_CONST_NONE ||
        identity.storage[1] >= NUM_CONST_COUNT)
        return false;
    *id_out = shared_identities[identity.storage[1]];
    return true;
}
