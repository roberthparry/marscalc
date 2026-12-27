/**
 * @file number_roots.c
 * @brief Exact integer nth roots, root remainders and perfect-power decisions.
 *
 * Native roots, bounded borrowed-buffer roots and wider owning Newton iteration
 * use floating seeds only as search estimates, verified by exact arithmetic.
 * Packed modular tests and odd
 * word-root lifting reject impossible powers without constructing an owner.
 * Negative odd roots truncate towards zero; even roots reject them. Public
 * multi-output updates are atomic.
 */
#include <errno.h>
#include <limits.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

#include "number-t.h"
#define MARS_NUMBER_CORE_INTERNAL_ACCESS
#include "number_core.h"
#define MARS_NUMBER_INTEGER_INTERNAL_ACCESS
#include "number_integer.h"
#define MARS_NUMZ_PRODUCTS_INTERNAL_ACCESS
#include "numz_products.h"
#define MARS_NUMZ_DIVIDE_INTERNAL_ACCESS
#include "numz_divide.h"
#define MARS_NUMZ_WORDS_INTERNAL_ACCESS
#include "numz_words.h"
#define MARS_NUMZ_GCD_INTERNAL_ACCESS
#include "numz_gcd.h"
#define MARS_NUMZ_SHIFT_INTERNAL_ACCESS
#include "numz_shift.h"
#define MARS_NUMZ_ROOT_INTERNAL_ACCESS
#include "numz_root.h"

_Static_assert((unsigned)NUMBER_INTEGER_ROOT_WORDS == (unsigned)NUMZ_ROOT_BOUNDED_WORDS,
               "The declaration-only bounded root interface matches its owning kernel");

/* Borrowed finite callers need the floor root and a witness, without owning integer intermediates. */
size_t num_integer_root_words(const number_integer_view_t *input, unsigned long degree,
                                uint64_t *root, bool *inexact)
{
    if (!input || !root || degree < 3) {
        errno = EINVAL;
        return SIZE_MAX;
    }
    if (input->count > (SIZE_MAX - 128) / 128) {
        errno = EOVERFLOW;
        return SIZE_MAX;
    }
    if (input->count && (!input->words || !input->words[input->count - 1])) {
        errno = EINVAL;
        return SIZE_MAX;
    }
    return numz_root_words(input->words, input->count, degree, root, NULL, NULL, inexact);
}

/* Finite consumers request only digits that can affect their final nearest-even result. */
size_t num_integer_cube_root_rounded_words(const number_integer_view_t *input, unsigned discarded,
                                            bool source_tail, uint64_t *root)
{
    return num_integer_root_rounded_words(input, 3, discarded, source_tail, root);
}

/* Exact midpoint witnesses and prefix certificates share one order-independent rounding interface. */
size_t num_integer_root_rounded_words(const number_integer_view_t *input, unsigned long degree,
                                       unsigned discarded, bool source_tail, uint64_t *root)
{
    if (!input || !root || degree < 3 || discarded < 2 || discarded > 63) {
        errno = EINVAL;
        return SIZE_MAX;
    }
    if (input->count > (SIZE_MAX - 128) / 128) {
        errno = EOVERFLOW;
        return SIZE_MAX;
    }
    if (input->count && (!input->words || !input->words[input->count - 1])) {
        errno = EINVAL;
        return SIZE_MAX;
    }
    return numz_root_rounded_words(input->words, input->count, degree, discarded, source_tail, root);
}

static bool bounded_power(unsigned __int128 root, unsigned long degree, unsigned __int128 value,
                          unsigned __int128 *power)
{
    unsigned __int128 result = 1;
    while (degree) {
        if ((degree & 1) && (__builtin_mul_overflow(result, root, &result) || result > value))
            return false;
        degree >>= 1;
        if (degree && (__builtin_mul_overflow(root, root, &root) || root > value))
            return false;
    }
    *power = result;
    return true;
}

/* The floating seed chooses only a search point; exact comparisons prove the integer result. */
static uint64_t native_root(unsigned __int128 value, unsigned long degree, unsigned __int128 *power)
{
    if (!value) {
        *power = value;
        return (uint64_t)value;
    }
    unsigned bits = (value >> 64) ? 128u - (unsigned)__builtin_clzll((uint64_t)(value >> 64)) :
                                    64u - (unsigned)__builtin_clzll((uint64_t)value);
    if (degree >= bits) {
        *power = 1;
        return 1;
    }
    uint64_t upper = UINT64_C(1) << ((bits - 1) / degree + 1), lower = 0;
    double approximation = degree == 3 ? cbrt((double)value) : pow((double)value, 1.0 / (double)degree);
    uint64_t candidate = approximation > 0 && approximation < (double)upper ? (uint64_t)approximation : upper;
    unsigned __int128 exact;
    if (bounded_power(candidate, degree, value, &exact)) {
        if (!bounded_power(candidate + 1, degree, value, power)) {
            *power = exact;
            return candidate;
        }
        lower = candidate + 1;
    } else {
        if (candidate && bounded_power(candidate - 1, degree, value, power))
            return candidate - 1;
        upper = candidate;
    }
    while (upper - lower > 1) {
        uint64_t middle = lower + (upper - lower) / 2;
        if (bounded_power(middle, degree, value, &exact))
            lower = middle;
        else
            upper = middle;
    }
    bounded_power(lower, degree, value, power);
    return lower;
}

static int power_order(number_t root, unsigned long degree, number_t value)
{
    number_t power = numz_power_unsigned_owned(root, degree);
    int order = num_is_valid(power) ? num_cmp(power, value) : 2;
    num_destroy(&power);
    return order;
}

static number_t root_seed(number_t value, unsigned long degree, size_t bits)
{
    number_integer_view_t view;
    if (!num_integer_borrow(&value, &view))
        return (number_t){0};
    uint64_t high = view.words[view.count - 1];
    unsigned shift = (unsigned)__builtin_clzll(high);
    high <<= shift;
    if (shift && view.count > 1)
        high |= view.words[view.count - 2] >> (64 - shift);
    size_t binary = (bits - 1) / degree;
    double logarithm = log2(ldexp((double)high, -63));
    double leading = exp2((logarithm + (double)((bits - 1) % degree)) / (double)degree);
    uint64_t significand = (uint64_t)(leading * 0x1p52) + 8;
    number_t head = num_integer_from_u128(significand, false);
    number_t seed = binary >= 52 ? number_shl_floor(head, (long)(binary - 52)) : number_shr_floor(head, (long)(52 - binary));
    num_destroy(&head);
    int order = num_is_valid(seed) ? power_order(seed, degree, value) : 2;
    if (order >= 0 && order != 2)
        return seed;
    num_destroy(&seed);
    if (order == 2)
        return (number_t){0};
    number_t one = num_create_from_long(1);
    seed = number_shl_floor(one, (long)(binary + 1));
    num_destroy(&one);
    return seed;
}

static number_t positive_root(number_t value, unsigned long degree)
{
    if (!num_is_valid(value))
        return (number_t){0};
    if (degree == 1 || num_is_zero(value) || num_is_one(value))
        return num_clone(value);
    if (degree == 2)
        return num_isqrt(value);
    size_t bits = num_bit_length(value);
    if (degree >= bits)
        return num_create_from_long(1);
    if (bits <= 128) {
        unsigned __int128 magnitude = num_word(&value, 0), power;
        if (bits > 64)
            magnitude |= (unsigned __int128)num_word(&value, 1) << 64;
        return num_integer_from_u128(native_root(magnitude, degree, &power), false);
    }
    number_integer_view_t view;
    if (num_integer_borrow(&value, &view) && view.count <= NUMZ_ROOT_BOUNDED_WORDS) {
        uint64_t root[NUMZ_ROOT_BOUNDED_WORDS];
        size_t count = numz_root_words(view.words, view.count, degree, root, NULL, NULL, NULL);
        return num_integer_from_words(root, count, false);
    }
    size_t shift = (bits - 1) / degree + 1;
    if (shift > LONG_MAX) {
        errno = EOVERFLOW;
        return (number_t){0};
    }
    number_t root = root_seed(value, degree, bits);
    number_t divisor = num_integer_from_u128(degree, false);
    while (num_is_valid(root)) {
        number_t power = numz_power_unsigned_owned(root, degree - 1), q = {0}, r = {0};
        bool ok = num_is_valid(power) && !num_divmod(value, power, &q, &r);
        num_destroy(&power);
        num_destroy(&r);
        number_t weight = num_integer_from_u128(degree - 1, false);
        number_t sum = num_addmul(q, root, weight), next = {0};
        num_destroy(&q);
        num_destroy(&weight);
        ok = ok && num_is_valid(sum) && !num_divmod(sum, divisor, &next, &r);
        num_destroy(&sum);
        num_destroy(&r);
        if (!ok) {
            num_destroy(&next);
            num_destroy(&root);
            break;
        }
        if (num_ge(next, root)) {
            num_destroy(&next);
            break;
        }
        num_destroy(&root);
        root = next;
    }
    num_destroy(&divisor);
    if (num_is_valid(root)) {
        int order = power_order(root, degree, value);
        if (order == 2)
            num_destroy(&root);
        else if (order > 0) {
            number_t previous = num_add_long(root, -1);
            num_destroy(&root);
            root = previous;
        }
    }
    return root;
}

/* Return the integer nth root, retaining the sign for odd negative inputs. */
number_t num_iroot(number_t number, unsigned long degree)
{
    number_integer_view_t view;
    if (!num_integer_borrow(&number, &view) || !degree || (view.negative && !(degree & 1))) {
        errno = EDOM;
        return (number_t){0};
    }
    if (view.count <= 2 && degree >= 3) {
        unsigned __int128 value = view.count ? view.words[0] : 0, power;
        if (view.count == 2)
            value |= (unsigned __int128)view.words[1] << 64;
        return num_integer_from_u128(native_root(value, degree, &power), view.negative);
    }
    if (view.count <= NUMZ_ROOT_BOUNDED_WORDS && degree >= 3) {
        uint64_t root[NUMZ_ROOT_BOUNDED_WORDS];
        size_t count = numz_root_words(view.words, view.count, degree, root, NULL, NULL, NULL);
        return num_integer_from_words(root, count, view.negative);
    }
    number_t magnitude = num_abs(number), root = positive_root(magnitude, degree);
    num_destroy(&magnitude);
    if (num_sign(number) < 0) {
        number_t negative = num_neg(root);
        num_destroy(&root);
        root = negative;
    }
    return root;
}

/* Compute root and n-root^degree before replacing independent caller-owned destinations. */
int num_irootrem(number_t number, unsigned long degree, number_t *root, number_t *remainder)
{
    if (!num_integer_distinct_outputs(root, remainder)) {
        errno = EINVAL;
        return -1;
    }
    number_integer_view_t view;
    number_t r, residual;
    if (degree >= 3 && num_integer_borrow(&number, &view) && view.count <= NUMZ_ROOT_BOUNDED_WORDS &&
        (!view.negative || (degree & 1))) {
        if (view.count <= 2) {
            unsigned __int128 value = view.count ? view.words[0] : 0, power;
            if (view.count == 2)
                value |= (unsigned __int128)view.words[1] << 64;
            uint64_t integral = native_root(value, degree, &power);
            r = num_integer_from_u128(integral, view.negative);
            residual = num_integer_from_u128(value - power, view.negative);
        } else {
            uint64_t integral[NUMZ_ROOT_BOUNDED_WORDS], rest[NUMZ_ROOT_BOUNDED_WORDS];
            size_t remainder_count;
            size_t count = numz_root_words(view.words, view.count, degree, integral, rest, &remainder_count, NULL);
            r = num_integer_from_words(integral, count, view.negative);
            residual = num_integer_from_words(rest, remainder_count, view.negative);
        }
    } else {
        r = num_iroot(number, degree);
        number_t power = num_is_valid(r) ? numz_power_unsigned_owned(r, degree) : (number_t){0};
        residual = num_sub(number, power);
        num_destroy(&power);
    }
    if (!num_is_valid(r) || !num_is_valid(residual)) {
        num_destroy(&r);
        num_destroy(&residual);
        return -1;
    }
    if (num_is_valid(*root)) num_destroy(root);
    if (num_is_valid(*remainder)) num_destroy(remainder);
    *root = r;
    *remainder = residual;
    return 0;
}

static const uint64_t square_residues_256[] = {
    UINT64_C(0x202021202030213), UINT64_C(0x202021202020213), UINT64_C(0x202021202030212), UINT64_C(0x202021202020212)
};
static const uint64_t square_residues_255[] = {
    UINT64_C(0x108a001442298213), UINT64_C(0x308841040321065), UINT64_C(0x24004a4004830180), UINT64_C(0x41042218003018)
};

/* Reject impossible modular residues before constructing an exact root. */
bool num_is_square(number_t number)
{
    number_integer_view_t view;
    if (!num_integer_borrow(&number, &view) || view.negative)
        return false;
    if (!view.count)
        return true;
    unsigned low = (unsigned)(view.words[0] & 255);
    if (!((square_residues_256[low / 64] >> (low % 64)) & 1))
        return false;
    const uint64_t mask = UINT64_C(0xffffffffffff);
    uint64_t residue = 0;
    size_t start = 0;
    while (start < view.count) {
        size_t block = view.count - start < 1536 ? view.count - start : 1536;
        size_t end = start + block;
        uint64_t sum = residue;
        for (size_t i = start; i < end; i += 3) {
            uint64_t first = view.words[i];
            sum += (first & mask) + (first >> 48);
            if (i + 1 < end) {
                uint64_t second = view.words[i + 1];
                sum += ((second & UINT32_MAX) << 16) + (second >> 32);
            }
            if (i + 2 < end) {
                uint64_t third = view.words[i + 2];
                sum += ((third & UINT16_MAX) << 32) + (third >> 16);
            }
        }
        residue = (sum & mask) + (sum >> 48);
        if (residue >= mask)
            residue -= mask;
        start = end;
    }
    uint64_t modulo_255 = residue % 255, modulo_63 = residue % 63;
    if (!((square_residues_255[modulo_255 / 64] >> (modulo_255 % 64)) & 1) ||
        !((UINT64_C(0x402483012450293) >> modulo_63) & 1))
        return false;
    if (view.count <= 2) {
        unsigned __int128 value = view.words[0];
        if (view.count == 2)
            value |= (unsigned __int128)view.words[1] << 64;
        uint64_t root = view.count == 1 ? numz_isqrt_word(view.words[0]) :
                                        numz_isqrt_pair(view.words[0], view.words[1]);
        return (unsigned __int128)root * root == value;
    }
    number_t root = num_isqrt(number), square = num_mul(root, root);
    bool result = num_is_valid(square) && num_eq(square, number);
    num_destroy(&root);
    num_destroy(&square);
    return result;
}

typedef struct {
    unsigned short degree;
    unsigned short modulus;
    unsigned short exponent;
    uint64_t inverse;
    uint64_t limit;
} power_trial_t;

/* Dense arithmetic constants: every modulus is prime and degree divides modulus-1. */
static const power_trial_t power_trials[] = {
    {  3,     7,   2, UINT64_C(12297829382473034411), UINT64_C(6148914691236517205)},
    {  5,    11,   2, UINT64_C(14757395258967641293), UINT64_C(3689348814741910323)},
    {  7,    29,   4, UINT64_C(7905747460161236407), UINT64_C(2635249153387078802)},
    { 11,    23,   2, UINT64_C(3353953467947191203), UINT64_C(1676976733973595601)},
    { 13,    53,   4, UINT64_C(5675921253449092805), UINT64_C(1418980313362273201)},
    { 17,   103,   6, UINT64_C(17361641481138401521), UINT64_C(1085102592571150095)},
    { 19,   191,  10, UINT64_C(9708812670373448219), UINT64_C(970881267037344821)},
    { 23,    47,   2, UINT64_C(15238614669586151335), UINT64_C(802032351030850070)},
    { 29,    59,   2, UINT64_C(3816567739388183093), UINT64_C(636094623231363848)},
    { 31,   311,  10, UINT64_C(17256631552825064415), UINT64_C(595056260442243600)},
    { 37,   149,   4, UINT64_C(1495681951922396077), UINT64_C(498560650640798692)},
    { 41,    83,   2, UINT64_C(10348173504763894809), UINT64_C(449920587163647600)},
    { 43,   173,   4, UINT64_C(9437869060967677571), UINT64_C(428994048225803525)},
    { 47,   283,   6, UINT64_C(5887258746928580303), UINT64_C(392483916461905353)},
    { 53,   107,   2, UINT64_C(2436362424829563421), UINT64_C(348051774975651917)},
    { 59,   709,  12, UINT64_C(14694863923124558067), UINT64_C(312656679215416129)},
    { 61,   367,   6, UINT64_C(5745707170499696405), UINT64_C(302405640552615600)},
    { 67,   269,   4, UINT64_C(17345445920055250027), UINT64_C(275324538413575397)},
    { 71,   569,   8, UINT64_C(1818693077689674103), UINT64_C(259813296812810586)},
    { 73,   293,   4, UINT64_C(9097024474706080249), UINT64_C(252695124297391118)},
    { 79,   317,   4, UINT64_C(11208148297950107311), UINT64_C(233503089540627235)},
    { 83,   167,   2, UINT64_C(11779246215742243803), UINT64_C(222249928598910260)},
    { 89,   179,   2, UINT64_C(17617676924329347049), UINT64_C(207266787345051141)},
    { 97,   389,   4, UINT64_C(11790702397628785569), UINT64_C(190172619316593315)},
    {101,   607,   6, UINT64_C(4200743699953660269), UINT64_C(182641030432767837)},
    {103,   619,   6, UINT64_C(15760325033848937303), UINT64_C(179094602657374287)},
    {107,   643,   6, UINT64_C(8619973866219416643), UINT64_C(172399477324388332)},
    {109,  1091,  10, UINT64_C(12015769075535579493), UINT64_C(169236184162472950)},
    {113,   227,   2, UINT64_C(10447713457676206225), UINT64_C(163245522776190722)},
    {127,   509,   4, UINT64_C(9150747060186627967), UINT64_C(145249953336295682)},
    {131,   263,   2, UINT64_C(281629680514649643), UINT64_C(140814840257324821)},
    {137,   823,   6, UINT64_C(16292379802327414201), UINT64_C(134647766961383588)},
    {139,   557,   4, UINT64_C(4246732448623781667), UINT64_C(132710389019493177)},
    {149,  1193,   8, UINT64_C(16094474695182830269), UINT64_C(123803651501406386)},
    {151,   907,   6, UINT64_C(8062815290495565607), UINT64_C(122163868037811600)},
    {157,  1571,  10, UINT64_C(6579730370240349621), UINT64_C(117495185182863386)},
    {163,   653,   4, UINT64_C(2263404180823257867), UINT64_C(113170209041162893)},
    {167,  2339,  14, UINT64_C(10162278172342986519), UINT64_C(110459545351554201)},
    {173,   347,   2, UINT64_C(9809829218388894501), UINT64_C(106628578460748853)},
    {179,   359,   2, UINT64_C(17107036403551874683), UINT64_C(103054436165975148)},
    {181,  1087,   6, UINT64_C(3770881385233444253), UINT64_C(101915713114417412)},
    {191,   383,   2, UINT64_C(2124755861893246783), UINT64_C(96579811904238490)},
    {193,   773,   4, UINT64_C(8124213711219232577), UINT64_C(95578984837873324)},
    {197,  3547,  18, UINT64_C(14513935692512591373), UINT64_C(93638294790403815)},
    {199,   797,   4, UINT64_C(2780916192016515319), UINT64_C(92697206400550510)},
    {211,  2111,  10, UINT64_C(13900627050804827995), UINT64_C(87425327363552377)},
    {223,  2677,  12, UINT64_C(7527595115280579359), UINT64_C(82720825442643729)},
    {227,  5449,  24, UINT64_C(1950316554048586955), UINT64_C(81263189752024456)},
    {229,  2749,  12, UINT64_C(2094390156840385773), UINT64_C(80553467570784068)},
    {233,   467,   2, UINT64_C(7204522363551799129), UINT64_C(79170575423646144)},
    {239,   479,   2, UINT64_C(7255204782128442895), UINT64_C(77183029597111094)},
    {241,  1447,   6, UINT64_C(17298606475760824337), UINT64_C(76542506529915151)},
    {251,   503,   2, UINT64_C(2939720171109091891), UINT64_C(73493004277727297)},
    {257,  1543,   6, UINT64_C(18374966859414961921), UINT64_C(71777214294589695)},
    {263,  1579,   6, UINT64_C(15430736487513693367), UINT64_C(70139711306880424)},
    {269,  2153,   8, UINT64_C(10354863773718001093), UINT64_C(68575256779589411)},
    {271,  1627,   6, UINT64_C(15383631589145234927), UINT64_C(68069166323651481)},
    {277,  1109,   4, UINT64_C(17181443938689762877), UINT64_C(66594743948409933)},
    {281,   563,   2, UINT64_C(14245350405676059433), UINT64_C(65646776063023315)},
    {283,  1699,   6, UINT64_C(5149444458738708755), UINT64_C(65182841249857072)},
    {293,   587,   2, UINT64_C(2707201348701401773), UINT64_C(62958170900032599)},
    {307,  1229,   4, UINT64_C(17305088903023944187), UINT64_C(60087114246610917)},
    {311,  1867,   6, UINT64_C(9134400602415662215), UINT64_C(59314289626075728)},
    {313,  1879,   6, UINT64_C(6365010734698503433), UINT64_C(58935284580541698)},
    {317,  8243,  26, UINT64_C(17050145153302519317), UINT64_C(58191621683626345)},
    {331,  1987,   6, UINT64_C(3455281367280943203), UINT64_C(55730344633563600)},
    {337,  3371,  10, UINT64_C(9196002980365592497), UINT64_C(54738112978366622)},
    {347,  2083,   6, UINT64_C(9941040754419844819), UINT64_C(53160645745560667)},
    {349,  3491,  10, UINT64_C(15751088062938241781), UINT64_C(52856000211202153)},
    {353,  4943,  14, UINT64_C(8779186981255537313), UINT64_C(52257065364616293)},
    {359,   719,   2, UINT64_C(5600822016808749655), UINT64_C(51383688227603207)},
    {367,  2203,   6, UINT64_C(9751139919072624015), UINT64_C(50263607830271257)},
    {373,  1493,   4, UINT64_C(3511310534137743069), UINT64_C(49455077945602015)},
    {379,  4549,  12, UINT64_C(17181268226964305331), UINT64_C(48672147951740241)},
    {383,  4597,  12, UINT64_C(14834457375202459263), UINT64_C(48163822646761231)},
    {389,  9337,  24, UINT64_C(12661389891209383757), UINT64_C(47420935922132523)},
    {397,  2383,   6, UINT64_C(185861401246443845), UINT64_C(46465350311610961)},
    {401,  3209,   8, UINT64_C(3220129888178724721), UINT64_C(46001855545410353)},
    {409,  1637,   4, UINT64_C(2074694932495450793), UINT64_C(45102063749901104)},
    {419,   839,   2, UINT64_C(1849076971589024267), UINT64_C(44025642180691053)},
    {421,  4211,  10, UINT64_C(14897608040525528621), UINT64_C(43816494236839790)},
    {431,   863,   2, UINT64_C(8046375605237577039), UINT64_C(42799870240625409)},
    {433,  1733,   4, UINT64_C(7540585914657253201), UINT64_C(42602180308798040)},
    {439,  4391,  10, UINT64_C(15379290047785184263), UINT64_C(42019918163347497)},
    {443,   887,   2, UINT64_C(15615189678648040307), UINT64_C(41640505809728107)},
    {449,  3593,   8, UINT64_C(205420312624827969), UINT64_C(41084062524965593)},
    {457, 13711,  30, UINT64_C(686202733595322489), UINT64_C(40364866682077793)},
    {461,  2767,   6, UINT64_C(3041111821262312197), UINT64_C(40014629227135686)},
    {463,  5557,  12, UINT64_C(8127723090792113455), UINT64_C(39841779856824085)},
    {467,  2803,   6, UINT64_C(15247201739725667931), UINT64_C(39500522641776341)},
    {479,  3833,   8, UINT64_C(8010277176057592351), UINT64_C(38510947961815347)},
    {487,  1949,   4, UINT64_C(2386334448960373207), UINT64_C(37878324586672590)},
    {491,   983,   2, UINT64_C(1051952818867347139), UINT64_C(37569743530976683)},
    {499,  1997,   4, UINT64_C(12494988971771199291), UINT64_C(36967422993405915)},
    {503,  3019,   6, UINT64_C(17969989256695189447), UINT64_C(36673447462643243)},
    {509,  1019,   2, UINT64_C(5436172123882971989), UINT64_C(36241147492553146)},
    {521, 16673,  32, UINT64_C(1805727346946616377), UINT64_C(35406418567580713)},
    {523,  5231,  10, UINT64_C(7195288319381928355), UINT64_C(35271021173440825)},
    {541,  9739,  18, UINT64_C(13911777416032342069), UINT64_C(34097493666745936)},
    {547,  5471,  10, UINT64_C(13219604528142859659), UINT64_C(33723480939139948)},
};

typedef struct {
    uint64_t divisor;
    unsigned short first;
    unsigned short end;
} power_group_t;

/* Packed trial-prime products and their exact word-radix residues share the same dense group index. */
static const power_group_t power_groups[] = {
    {UINT64_C(0xe221f97c30e94e1d),  0,  15},
    {UINT64_C(0x6329899ea9f2714b), 15,  25},
    {UINT64_C(0x58edcb4c9ed39c8b), 25,  34},
    {UINT64_C(0x9966ff94fd516fb), 34,  42},
    {UINT64_C(0x3bd7632c1f36eb51), 42,  50},
    {UINT64_C(0xfd14b3c90d88a9), 50,  57},
    {UINT64_C(0x2ad3dbe0cca85ff), 57,  64},
    {UINT64_C(0x787f9a02c3388a7), 64,  71},
    {UINT64_C(0x1113c5cc6d101657), 71,  78},
    {UINT64_C(0x2456c94f936bdb15), 78,  85},
    {UINT64_C(0x4236a30b85ffe139), 85,  92},
    {UINT64_C(0x805437b38eada69d), 92,  99},
    {UINT64_C(0x223), 99, 100},
};

static const uint64_t power_group_remainders[][5] = {
    {0x1dde0683cf16b1e3ULL, 0x9581ca13918612e1ULL, 0x859746250b7e8e60ULL, 0xc74735bc9fe45526ULL, 0x8ee037d8ff905c94ULL},
    {0x39acecc2ac1b1d6aULL, 0x19e52d18523301aeULL, 0x453f0268c7763e75ULL, 0x5330f407e7771f47ULL, 0x450731a848314e8dULL},
    {0x4e246966c258c6eaULL, 0x330525d975a75341ULL, 0x7eb097d71436069ULL, 0x138ff552944ee241ULL, 0x524aaa88e9736e28ULL},
    {0x6b8a0ade45baa82ULL, 0x89711045e61329aULL, 0x3e1b8a222a84d3aULL, 0x183041337e65524ULL, 0x1d25c13e23e4caeULL},
    {0x10a2734f832452bcULL, 0x6f6445ae3723ad8ULL, 0xbff1633fbfd8eadULL, 0x19da4be678ed95a5ULL, 0x14828cfa3796ccd4ULL},
    {0xf122cf605c45aeULL, 0x54ee99d971a912ULL, 0x1517f13274f3c4ULL, 0x1276ffcbf064a6ULL, 0xf631ab09d9d79aULL},
    {0x1b6167940d8465fULL, 0x239c591b8a40fb1ULL, 0x1dec6a25e889e8dULL, 0x240af8014363136ULL, 0x1807062cddcf045ULL},
    {0x778d25a4d5b6279ULL, 0x44042ad27a4f9b1ULL, 0x38160b87003c88bULL, 0x75281e0e48cdd20ULL, 0x697e6af9fc53682ULL},
    {0x10eb2ed2091ec73eULL, 0x81512339852a3c3ULL, 0xce11e56a2a3574fULL, 0x151b7e0c37e6ce0ULL, 0xb5c6d3ee17252e3ULL},
    {0x1a07ed2f80d026dULL, 0x5146573261c6757ULL, 0x19e62ce1d374f4fULL, 0x863fc30dc8aea82ULL, 0x10cd9d9044076064ULL},
    {0x395c16dd6e005c55ULL, 0xc0514f8860a9848ULL, 0x5322fb1a941b75cULL, 0x39750e8d873e7e22ULL, 0x3c37a16fed6cfed8ULL},
    {0x7fabc84c71525963ULL, 0x5e7c7f0af3f46abaULL, 0x13efff03ea09ffa3ULL, 0x49ce3f87db5be0a0ULL, 0x7d9c0176813ad108ULL},
    {0x3cULL, 0x13eULL, 0x1e2ULL, 0x1dcULL, 0x74ULL},
};

static size_t magnitude_twos(const uint64_t *words, size_t count)
{
    size_t first = 0;
    while (first < count && !words[first])
        ++first;
    return first == count ? 0 : first * 64 + (unsigned)__builtin_ctzll(words[first]);
}

static bool possible_power_residue(const uint64_t *words, size_t count, const power_trial_t *trial)
{
    uint64_t modulus = trial->modulus, residue = numz_remainder_word(words, count, modulus);
    if (!residue)
        return true;
    unsigned exponent = trial->exponent;
    uint64_t power = 1;
    while (exponent) {
        if (exponent & 1)
            power = power * residue % modulus;
        residue = residue * residue % modulus;
        exponent >>= 1;
    }
    return power == 1;
}

static bool possible_odd_root(number_t value, const uint64_t *words, size_t bits,
                              unsigned long degree, number_t *root)
{
    size_t root_bits = (bits - 1) / degree + 1;
    if (root_bits > 64) {
        *root = positive_root(value, degree);
        return true;
    }
    uint64_t candidate = numz_root_odd_word(words[0], degree);
    if (root_bits < 64 && (candidate >> root_bits))
        return false;
    *root = num_integer_from_u128(candidate, false);
    return true;
}

/* Trial-factor valuations restrict admissible prime exponents before any root is constructed. */
bool num_is_power(number_t number)
{
    number_integer_view_t view;
    if (!num_integer_borrow(&number, &view))
        return false;
    if (!view.count || (view.count == 1 && view.words[0] == 1))
        return true;
    const uint64_t *words = view.words;
    size_t count = view.count, valuation = magnitude_twos(words, count);
    if (valuation == 1)
        return false;
    if (valuation / 64 + 1 == count && !(words[count - 1] & (words[count - 1] - 1)))
        return !view.negative || (valuation & (valuation - 1)) != 0;
    uint64_t small[64], *scratch = NULL;
    size_t common = valuation;
    bool result = false;
    if (valuation) {
        size_t whole = valuation / 64;
        count -= whole;
        if (count > SIZE_MAX / sizeof(*scratch)) {
            errno = EOVERFLOW;
            return false;
        }
        scratch = count <= 64 ? small : malloc(count * sizeof(*scratch));
        if (!scratch)
            return false;
        unsigned shift = valuation % 64;
        if (shift)
            numz_shift_right_words_discard(scratch, words + whole, count, shift);
        else
            memcpy(scratch, words + whole, count * sizeof(*scratch));
        count -= scratch[count - 1] == 0;
        words = scratch;
    }
    for (size_t group = 0; group < sizeof(power_groups) / sizeof(*power_groups); ++group) {
        const power_group_t *batch = power_groups + group;
        uint64_t remainder = numz_remainder_folded_words(words, count, batch->divisor, power_group_remainders[group]);
        for (unsigned i = batch->first; i < batch->end; ++i) {
            uint64_t prime = power_trials[i].degree;
            if (remainder * power_trials[i].inverse > power_trials[i].limit)
                continue;
            /* The usual rejected input needs no copy or quotient at all. */
            if (numz_remainder_word(words, count, prime * prime))
                goto done;
            if (!scratch) {
                if (count > SIZE_MAX / sizeof(*scratch)) {
                    errno = EOVERFLOW;
                    goto done;
                }
                scratch = count <= 64 ? small : malloc(count * sizeof(*scratch));
                if (!scratch)
                    goto done;
                memcpy(scratch, words, count * sizeof(*scratch));
                words = scratch;
            }
            size_t exponent = 0;
            do {
                numz_word_division_t quotient = numz_words_div_word(scratch, words, count, prime);
                count = quotient.quotient_count;
                ++exponent;
            } while (count && numz_remainder_word(words, count, prime) == 0);
            common = common ? (size_t)numz_gcd_word(common, exponent) : exponent;
            if (common == 1)
                goto done;
            if (count == 1 && words[0] == 1) {
                result = !view.negative || (common & (common - 1)) != 0;
                goto done;
            }
        }
    }
    /* Every unremoved prime exceeds 547, hence any base exceeds 2^9. */
    size_t bits = count * 64 - (unsigned)__builtin_clzll(words[count - 1]);
    size_t bound = (bits - 1) / 9;
    if (common && bound > common)
        bound = common;
    if (bound < (view.negative ? 3u : 2u))
        goto done;
    number_t magnitude = num_integer_from_words(words, count, false);
    if (!num_is_valid(magnitude))
        goto done;
    if (!view.negative && (!common || common % 2 == 0) && num_is_square(magnitude)) {
        result = true;
    } else {
        for (size_t i = 0; !result && i < sizeof(power_trials) / sizeof(*power_trials); ++i) {
            unsigned long degree = power_trials[i].degree;
            if (degree > bound)
                break;
            if ((common && common % degree) || !possible_power_residue(words, count, power_trials + i))
                continue;
            number_t root;
            if (!possible_odd_root(magnitude, words, bits, degree, &root))
                continue;
            if (!num_is_valid(root))
                break;
            result = power_order(root, degree, magnitude) == 0;
            num_destroy(&root);
        }
        if (!result && bound > 547) {
            number_t degree = num_create_from_long(547);
            while (num_is_valid(degree)) {
                number_t next = num_next_prime(degree);
                num_destroy(&degree);
                degree = next;
                unsigned long d;
                if (!num_to_ulong(degree, &d) || d > bound)
                    break;
                if (common && common % d)
                    continue;
                number_t root;
                if (!possible_odd_root(magnitude, words, bits, d, &root))
                    continue;
                if (!num_is_valid(root))
                    break;
                result = power_order(root, d, magnitude) == 0;
                num_destroy(&root);
                if (result)
                    break;
            }
            num_destroy(&degree);
        }
    }
    num_destroy(&magnitude);
done:
    if (scratch && scratch != small)
        free(scratch);
    return result;
}
