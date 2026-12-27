/**
 * @file numz_fibonacci.c
 * @brief Exact Fibonacci and Lucas doubling with native prefixes and shared word squares.
 *
 * Cassini's identity gives F(2k-1)=F(k)^2+F(k-1)^2 and
 * F(2k+1)=4*F(k)^2-F(k-1)^2+2*(-1)^k. Adjacent predecessor pairs
 * use one fused combination per doubling and one product for the final result.
 * Only the final owning result is constructed. Native prefixes are proved
 * bounded by F(186); wider scratch is checked before allocation.
 */
#include <errno.h>
#include <limits.h>
#include <stdlib.h>

#include "number-t.h"
#define MARS_NUMBER_INTEGER_INTERNAL_ACCESS
#include "number_integer.h"
#define MARS_NUMBER_PRIMITIVE_INTERNAL_ACCESS
#include "number_primitive.h"
#define MARS_NUMZ_MULTIPLY_INTERNAL_ACCESS
#include "numz_multiply.h"
#define MARS_NUMZ_WORDS_INTERNAL_ACCESS
#include "numz_words.h"
#define MARS_NUMZ_SEQUENCES_INTERNAL_ACCESS
#include "numz_sequences.h"

/* Complete native-word Fibonacci prefix; every value is independently checked against the sequence recurrence. */
static const uint64_t fibonacci_words[] = {
    UINT64_C(0), UINT64_C(1), UINT64_C(1),
    UINT64_C(2), UINT64_C(3), UINT64_C(5),
    UINT64_C(8), UINT64_C(13), UINT64_C(21),
    UINT64_C(34), UINT64_C(55), UINT64_C(89),
    UINT64_C(144), UINT64_C(233), UINT64_C(377),
    UINT64_C(610), UINT64_C(987), UINT64_C(1597),
    UINT64_C(2584), UINT64_C(4181), UINT64_C(6765),
    UINT64_C(10946), UINT64_C(17711), UINT64_C(28657),
    UINT64_C(46368), UINT64_C(75025), UINT64_C(121393),
    UINT64_C(196418), UINT64_C(317811), UINT64_C(514229),
    UINT64_C(832040), UINT64_C(1346269), UINT64_C(2178309),
    UINT64_C(3524578), UINT64_C(5702887), UINT64_C(9227465),
    UINT64_C(14930352), UINT64_C(24157817), UINT64_C(39088169),
    UINT64_C(63245986), UINT64_C(102334155), UINT64_C(165580141),
    UINT64_C(267914296), UINT64_C(433494437), UINT64_C(701408733),
    UINT64_C(1134903170), UINT64_C(1836311903), UINT64_C(2971215073),
    UINT64_C(4807526976), UINT64_C(7778742049), UINT64_C(12586269025),
    UINT64_C(20365011074), UINT64_C(32951280099), UINT64_C(53316291173),
    UINT64_C(86267571272), UINT64_C(139583862445), UINT64_C(225851433717),
    UINT64_C(365435296162), UINT64_C(591286729879), UINT64_C(956722026041),
    UINT64_C(1548008755920), UINT64_C(2504730781961), UINT64_C(4052739537881),
    UINT64_C(6557470319842), UINT64_C(10610209857723), UINT64_C(17167680177565),
    UINT64_C(27777890035288), UINT64_C(44945570212853), UINT64_C(72723460248141),
    UINT64_C(117669030460994), UINT64_C(190392490709135), UINT64_C(308061521170129),
    UINT64_C(498454011879264), UINT64_C(806515533049393), UINT64_C(1304969544928657),
    UINT64_C(2111485077978050), UINT64_C(3416454622906707), UINT64_C(5527939700884757),
    UINT64_C(8944394323791464), UINT64_C(14472334024676221), UINT64_C(23416728348467685),
    UINT64_C(37889062373143906), UINT64_C(61305790721611591), UINT64_C(99194853094755497),
    UINT64_C(160500643816367088), UINT64_C(259695496911122585), UINT64_C(420196140727489673),
    UINT64_C(679891637638612258), UINT64_C(1100087778366101931), UINT64_C(1779979416004714189),
    UINT64_C(2880067194370816120), UINT64_C(4660046610375530309), UINT64_C(7540113804746346429),
    UINT64_C(12200160415121876738),
};

/* Complete two-word native prefix: the widest primitive representation needs no multiword evaluation. */
static const __uint128_t fibonacci_pairs[] = {
    ((__uint128_t)UINT64_C(1) << 64) | UINT64_C(1293530146158671551),
    ((__uint128_t)UINT64_C(1) << 64) | UINT64_C(13493690561280548289),
    ((__uint128_t)UINT64_C(2) << 64) | UINT64_C(14787220707439219840),
    ((__uint128_t)UINT64_C(4) << 64) | UINT64_C(9834167195010216513),
    ((__uint128_t)UINT64_C(7) << 64) | UINT64_C(6174643828739884737),
    ((__uint128_t)UINT64_C(11) << 64) | UINT64_C(16008811023750101250),
    ((__uint128_t)UINT64_C(19) << 64) | UINT64_C(3736710778780434371),
    ((__uint128_t)UINT64_C(31) << 64) | UINT64_C(1298777728820984005),
    ((__uint128_t)UINT64_C(50) << 64) | UINT64_C(5035488507601418376),
    ((__uint128_t)UINT64_C(81) << 64) | UINT64_C(6334266236422402381),
    ((__uint128_t)UINT64_C(131) << 64) | UINT64_C(11369754744023820757),
    ((__uint128_t)UINT64_C(212) << 64) | UINT64_C(17704020980446223138),
    ((__uint128_t)UINT64_C(344) << 64) | UINT64_C(10627031650760492279),
    ((__uint128_t)UINT64_C(557) << 64) | UINT64_C(9884308557497163801),
    ((__uint128_t)UINT64_C(902) << 64) | UINT64_C(2064596134548104464),
    ((__uint128_t)UINT64_C(1459) << 64) | UINT64_C(11948904692045268265),
    ((__uint128_t)UINT64_C(2361) << 64) | UINT64_C(14013500826593372729),
    ((__uint128_t)UINT64_C(3821) << 64) | UINT64_C(7515661444929089378),
    ((__uint128_t)UINT64_C(6183) << 64) | UINT64_C(3082418197812910491),
    ((__uint128_t)UINT64_C(10004) << 64) | UINT64_C(10598079642741999869),
    ((__uint128_t)UINT64_C(16187) << 64) | UINT64_C(13680497840554910360),
    ((__uint128_t)UINT64_C(26192) << 64) | UINT64_C(5831833409587358613),
    ((__uint128_t)UINT64_C(42380) << 64) | UINT64_C(1065587176432717357),
    ((__uint128_t)UINT64_C(68572) << 64) | UINT64_C(6897420586020075970),
    ((__uint128_t)UINT64_C(110952) << 64) | UINT64_C(7963007762452793327),
    ((__uint128_t)UINT64_C(179524) << 64) | UINT64_C(14860428348472869297),
    ((__uint128_t)UINT64_C(290477) << 64) | UINT64_C(4376692037216111008),
    ((__uint128_t)UINT64_C(470002) << 64) | UINT64_C(790376311979428689),
    ((__uint128_t)UINT64_C(760479) << 64) | UINT64_C(5167068349195539697),
    ((__uint128_t)UINT64_C(1230481) << 64) | UINT64_C(5957444661174968386),
    ((__uint128_t)UINT64_C(1990960) << 64) | UINT64_C(11124513010370508083),
    ((__uint128_t)UINT64_C(3221441) << 64) | UINT64_C(17081957671545476469),
    ((__uint128_t)UINT64_C(5212402) << 64) | UINT64_C(9759726608206432936),
    ((__uint128_t)UINT64_C(8433844) << 64) | UINT64_C(8394940206042357789),
    ((__uint128_t)UINT64_C(13646246) << 64) | UINT64_C(18154666814248790725),
    ((__uint128_t)UINT64_C(22080091) << 64) | UINT64_C(8102862946581596898),
    ((__uint128_t)UINT64_C(35726338) << 64) | UINT64_C(7810785687120836007),
    ((__uint128_t)UINT64_C(57806429) << 64) | UINT64_C(15913648633702432905),
    ((__uint128_t)UINT64_C(93532768) << 64) | UINT64_C(5277690247113717296),
    ((__uint128_t)UINT64_C(151339198) << 64) | UINT64_C(2744594807106598585),
    ((__uint128_t)UINT64_C(244871966) << 64) | UINT64_C(8022285054220315881),
    ((__uint128_t)UINT64_C(396211164) << 64) | UINT64_C(10766879861326914466),
    ((__uint128_t)UINT64_C(641083131) << 64) | UINT64_C(342420841837678731),
    ((__uint128_t)UINT64_C(1037294295) << 64) | UINT64_C(11109300703164593197),
    ((__uint128_t)UINT64_C(1678377426) << 64) | UINT64_C(11451721545002271928),
    ((__uint128_t)UINT64_C(2715671722) << 64) | UINT64_C(4114278174457313509),
    ((__uint128_t)UINT64_C(4394049148) << 64) | UINT64_C(15565999719459585437),
    ((__uint128_t)UINT64_C(7109720871) << 64) | UINT64_C(1233533820207347330),
    ((__uint128_t)UINT64_C(11503770019) << 64) | UINT64_C(16799533539666932767),
    ((__uint128_t)UINT64_C(18613490890) << 64) | UINT64_C(18033067359874280097),
    ((__uint128_t)UINT64_C(30117260910) << 64) | UINT64_C(16385856825831661248),
    ((__uint128_t)UINT64_C(48730751801) << 64) | UINT64_C(15972180111996389729),
    ((__uint128_t)UINT64_C(78848012712) << 64) | UINT64_C(13911292864118499361),
    ((__uint128_t)UINT64_C(127578764514) << 64) | UINT64_C(11436728902405337474),
    ((__uint128_t)UINT64_C(206426777227) << 64) | UINT64_C(6901277692814285219),
    ((__uint128_t)UINT64_C(334005541741) << 64) | UINT64_C(18338006595219622693),
    ((__uint128_t)UINT64_C(540432318969) << 64) | UINT64_C(6792540214324356296),
    ((__uint128_t)UINT64_C(874437860711) << 64) | UINT64_C(6683802735834427373),
    ((__uint128_t)UINT64_C(1414870179680) << 64) | UINT64_C(13476342950158783669),
    ((__uint128_t)UINT64_C(2289308040392) << 64) | UINT64_C(1713401612283659426),
    ((__uint128_t)UINT64_C(3704178220072) << 64) | UINT64_C(15189744562442443095),
    ((__uint128_t)UINT64_C(5993486260464) << 64) | UINT64_C(16903146174726102521),
    ((__uint128_t)UINT64_C(9697664480537) << 64) | UINT64_C(13646146663458994000),
    ((__uint128_t)UINT64_C(15691150741002) << 64) | UINT64_C(12102548764475544905),
    ((__uint128_t)UINT64_C(25388815221540) << 64) | UINT64_C(7301951354224987289),
    ((__uint128_t)UINT64_C(41079965962543) << 64) | UINT64_C(957756044990980578),
    ((__uint128_t)UINT64_C(66468781184083) << 64) | UINT64_C(8259707399215967867),
    ((__uint128_t)UINT64_C(107548747146626) << 64) | UINT64_C(9217463444206948445),
    ((__uint128_t)UINT64_C(174017528330709) << 64) | UINT64_C(17477170843422916312),
    ((__uint128_t)UINT64_C(281566275477336) << 64) | UINT64_C(8247890213920313141),
    ((__uint128_t)UINT64_C(455583803808046) << 64) | UINT64_C(7278316983633677837),
    ((__uint128_t)UINT64_C(737150079285382) << 64) | UINT64_C(15526207197553990978),
    ((__uint128_t)UINT64_C(1192733883093429) << 64) | UINT64_C(4357780107478117199),
    ((__uint128_t)UINT64_C(1929883962378812) << 64) | UINT64_C(1437243231322556561),
    ((__uint128_t)UINT64_C(3122617845472241) << 64) | UINT64_C(5795023338800673760),
    ((__uint128_t)UINT64_C(5052501807851053) << 64) | UINT64_C(7232266570123230321),
    ((__uint128_t)UINT64_C(8175119653323294) << 64) | UINT64_C(13027289908923904081),
    ((__uint128_t)UINT64_C(13227621461174348) << 64) | UINT64_C(1812812405337582786),
    ((__uint128_t)UINT64_C(21402741114497642) << 64) | UINT64_C(14840102314261486867),
    ((__uint128_t)UINT64_C(34630362575671990) << 64) | UINT64_C(16652914719599069653),
    ((__uint128_t)UINT64_C(56033103690169633) << 64) | UINT64_C(13046272960151004904),
    ((__uint128_t)UINT64_C(90663466265841624) << 64) | UINT64_C(11252443606040522941),
    ((__uint128_t)UINT64_C(146696569956011258) << 64) | UINT64_C(5851972492481976229),
    ((__uint128_t)UINT64_C(237360036221852882) << 64) | UINT64_C(17104416098522499170),
    ((__uint128_t)UINT64_C(384056606177864141) << 64) | UINT64_C(4509644517294923783),
    ((__uint128_t)UINT64_C(621416642399717024) << 64) | UINT64_C(3167316542107871337),
    ((__uint128_t)UINT64_C(1005473248577581165) << 64) | UINT64_C(7676961059402795120),
    ((__uint128_t)UINT64_C(1626889890977298189) << 64) | UINT64_C(10844277601510666457),
    ((__uint128_t)UINT64_C(2632363139554879355) << 64) | UINT64_C(74494587203909961),
    ((__uint128_t)UINT64_C(4259253030532177544) << 64) | UINT64_C(10918772188714576418),
    ((__uint128_t)UINT64_C(6891616170087056899) << 64) | UINT64_C(10993266775918486379),
    ((__uint128_t)UINT64_C(11150869200619234444) << 64) | UINT64_C(3465294890923511181),
    ((__uint128_t)UINT64_C(18042485370706291343) << 64) | UINT64_C(14458561666841997560),
};

static void native_pair(unsigned long n, __uint128_t *first, __uint128_t *second)
{
    if (n <= 93) {
        *first = fibonacci_words[n];
        *second = n ? fibonacci_words[n - 1] : 1;
        return;
    }
    *first = fibonacci_pairs[n - 94];
    *second = n == 94 ? fibonacci_words[93] : fibonacci_pairs[n - 95];
}

static size_t store_pair(uint64_t *words, __uint128_t value)
{
    words[0] = (uint64_t)value;
    words[1] = (uint64_t)(value >> 64);
    return words[1] ? 2 : words[0] != 0;
}

typedef struct {
    size_t first;
    size_t second;
} pair_counts_t;

static size_t final_product(uint64_t *output, const uint64_t *a, size_t na,
                             const uint64_t *b, size_t nb, uint64_t *workspace)
{
    if ((na == 1 && nb == 2) || (na == 2 && nb == 1)) {
        const uint64_t *pair = na == 2 ? a : b;
        uint64_t word = na == 1 ? a[0] : b[0];
        __uint128_t low = (__uint128_t)pair[0] * word;
        __uint128_t high = (__uint128_t)pair[1] * word + (low >> 64);
        output[0] = (uint64_t)low;
        output[1] = (uint64_t)high;
        output[2] = (uint64_t)(high >> 64);
        return 2 + (output[2] != 0);
    }
    if (na == 1)
        return nb + (numz_words_mul_word(output, b, nb, a[0]) != 0);
    if (nb == 1)
        return na + (numz_words_mul_word(output, a, na, b[0]) != 0);
    if (na == 2 && nb == 2)
        return 4 - (numz_words_mul_pair(output, a, b) == 0);
    if (na < nb) {
        const uint64_t *swap = a;
        a = b;
        b = swap;
        size_t count = na;
        na = nb;
        nb = count;
    }
    if (nb < NUMZ_MULTIPLY_RECURSIVE_WORDS)
        return na + nb - (numz_words_mul(output, a, na, b, nb) == 0);
    return numz_multiply_words(output, a, na, b, nb, workspace);
}

/* Odd final steps factor into (2F(k)+F(k-1))*(2F(k)-F(k-1)) plus the Cassini correction. */
static pair_counts_t final_factors(uint64_t *sum_words, uint64_t *linear_words,
                                    const uint64_t *a, size_t na, const uint64_t *b)
{
    uint64_t sum_carry = 0;
    int64_t linear_carry = 0;
    for (size_t i = 0; i < na; ++i) {
        uint64_t x = a[i], y = b[i];
        __uint128_t sum = (__uint128_t)2 * x + y + sum_carry;
        __int128 linear = (__int128)2 * x - y + linear_carry;
        sum_words[i] = (uint64_t)sum;
        linear_words[i] = (uint64_t)linear;
        sum_carry = (uint64_t)(sum >> 64);
        linear_carry = (int64_t)(linear >> 64);
    }
    sum_words[na] = sum_carry;
    linear_words[na] = (uint64_t)linear_carry;
    size_t ns = na + (sum_carry != 0), nl = na + (linear_carry != 0);
    while (nl && !linear_words[nl - 1])
        --nl;
    return (pair_counts_t){ns, nl};
}

static size_t even_factor(uint64_t *output, const uint64_t *a, size_t na, const uint64_t *b)
{
    uint64_t carry = 0;
    for (size_t i = 0; i < na; ++i) {
        __uint128_t value = (__uint128_t)2 * b[i] + a[i] + carry;
        output[i] = (uint64_t)value;
        carry = (uint64_t)(value >> 64);
    }
    output[na] = carry;
    return na + (carry != 0);
}

static size_t correct_odd(uint64_t *words, size_t count, bool subtract)
{
    uint64_t old = words[0];
    words[0] = subtract ? old - 2 : old + 2;
    bool carry = subtract ? old < 2 : words[0] < old;
    size_t i = 1;
    while (carry && i < count) {
        old = words[i];
        words[i++] = subtract ? old - 1 : old + 1;
        carry = subtract ? old == 0 : old == UINT64_MAX;
    }
    if (carry)
        words[count++] = 1;
    while (count && !words[count - 1])
        --count;
    return count;
}

/* Combine both squares into the selected adjacent pair, carrying the signed correction in the same pass. */
static pair_counts_t advance_pair(uint64_t *a, uint64_t *b, const uint64_t *c, size_t nc,
                                   const uint64_t *d, bool odd, bool previous_odd)
{
    int64_t first_carry = previous_odd ? -2 : 2, second_carry = odd ? first_carry : 0;
    for (size_t i = 0; i < nc; ++i) {
        uint64_t x = c[i], y = d[i];
        __int128 first = odd ? (__int128)4 * x - y + first_carry :
                              (__int128)3 * x - (__int128)2 * y + first_carry;
        __int128 second = odd ? (__int128)3 * x - (__int128)2 * y + second_carry :
                               (__int128)x + y + second_carry;
        a[i] = (uint64_t)first;
        b[i] = (uint64_t)second;
        first_carry = (int64_t)(first >> 64);
        second_carry = (int64_t)(second >> 64);
    }
    /* The predecessor for an even step is a sum of squares without a Cassini correction. */
    a[nc] = (uint64_t)first_carry;
    b[nc] = (uint64_t)second_carry;
    size_t na = nc + (a[nc] != 0), nb = nc + (b[nc] != 0);
    while (na && !a[na - 1])
        --na;
    while (nb && !b[nb - 1])
        --nb;
    return (pair_counts_t){na, nb};
}

/* Advance adjacent predecessor pairs, then fill only the requested final product. */
static size_t double_pair(unsigned long n, unsigned remaining, unsigned long prefix,
                          __uint128_t first, __uint128_t second, uint64_t *storage, size_t stride, uint64_t *output)
{
    uint64_t *a = storage, *b = a + stride, *c = b + stride, *d = c + stride, *e = d + stride;
    uint64_t *workspace = e + stride;
    size_t na = store_pair(a, first), nb = store_pair(b, second);
    for (unsigned i = remaining; i-- > 0;) {
        /* Adjacent Fibonacci magnitudes differ by less than a factor of two.
         * Their squares differ by less than four: each shorter span needs at
         * most one explicit zero word, prepared outside the arithmetic loop. */
        if (nb < na)
            b[nb] = 0;
        if (!i) {
            size_t nc;
            if (n & 1) {
                pair_counts_t factors = final_factors(d, e, a, na, b);
                nc = final_product(output, d, factors.first, e, factors.second, workspace);
                nc = correct_odd(output, nc, prefix & 1);
            } else {
                size_t ne = even_factor(e, a, na, b);
                nc = final_product(output, a, na, e, ne, workspace);
            }
            return nc;
        }
        size_t nc = na < NUMZ_SQUARE_RECURSIVE_WORDS ? 2 * na - (numz_words_square(c, a, na) == 0) :
                                                                     numz_multiply_square(c, a, na, workspace);
        size_t nd = nb < NUMZ_SQUARE_RECURSIVE_WORDS ? 2 * nb - (numz_words_square(d, b, nb) == 0) :
                                                                     numz_multiply_square(d, b, nb, workspace);
        if (nd < nc)
            d[nd] = 0;
        pair_counts_t next = advance_pair(a, b, c, nc, d, (n >> i) & 1, prefix & 1);
        na = next.first;
        nb = next.second;
        prefix = (prefix << 1) | ((n >> i) & 1);
    }
    return 0;
}

/* Keep the wide workspace frame out of native-prefix and single-final-product calculations. */
static __attribute__((noinline)) size_t large_fibonacci(unsigned long n, uint64_t *output)
{
    unsigned remaining = 0;
    unsigned long prefix = n;
    while (prefix > 186) {
        prefix >>= 1;
        ++remaining;
    }
    __uint128_t a, b;
    native_pair(prefix, &a, &b);
    /* F(k) < phi^k < 2^(3k/4); the final linear factor needs two further bits.
     * The ceiling uses only a shift and subtraction, with no product overflow. */
    unsigned long half = n / 2;
    size_t bits = half - half / 4 + 2;
    size_t capacity = bits / 64 + 1, limit = SIZE_MAX / sizeof(uint64_t);
    if (capacity > (limit - 10) / 5) {
        errno = EOVERFLOW;
        return 0;
    }
    size_t stride = capacity + 2, words = 5 * stride;
    size_t workspace = capacity < NUMZ_SQUARE_RECURSIVE_WORDS ? 0 : numz_square_workspace_words(capacity);
    size_t product_workspace = capacity < NUMZ_MULTIPLY_RECURSIVE_WORDS ? 0 :
                                                                        numz_multiply_workspace_words(capacity, capacity);
    if (product_workspace > workspace)
        workspace = product_workspace;
    if (workspace == SIZE_MAX || workspace > limit - words) {
        errno = EOVERFLOW;
        return 0;
    }
    words += workspace;
    uint64_t small[256];
    uint64_t *storage = words <= sizeof(small) / sizeof(*small) ? small : malloc(words * sizeof(*storage));
    if (!storage)
        return 0;
    size_t result = double_pair(n, remaining, prefix, a, b, storage, stride, output);
    if (storage != small)
        free(storage);
    return result;
}

/* Fill the owner's complete final product span; no scratch storage escapes. */
size_t numz_fibonacci_words(unsigned long n, uint64_t *output)
{
    if (n > 373)
        return large_fibonacci(n, output);
    __uint128_t first, second;
    native_pair(n <= 186 ? n : n / 2, &first, &second);
    uint64_t a[2], b[2], sum[3], linear[3];
    size_t na = store_pair(a, first), count;
    store_pair(b, second);
    if (n & 1) {
        pair_counts_t factors;
        if (n / 2 <= 93) {
            factors.first = store_pair(sum, 2 * first + second);
            factors.second = store_pair(linear, 2 * first - second);
        } else {
            factors = final_factors(sum, linear, a, na, b);
        }
        count = final_product(output, sum, factors.first, linear, factors.second, NULL);
        count = correct_odd(output, count, (n / 2) & 1);
    } else {
        size_t ne = even_factor(linear, a, na, b);
        count = final_product(output, a, na, linear, ne, NULL);
    }
    return count;
}

/* Native prefixes stay in the owning handle; multiword kernels write directly to their final allocation. */
number_t numz_fibonacci(unsigned long n)
{
    if (n > 186)
        return numz_fibonacci_owned(n);
    /* The complete native prefix crosses the unsigned widths at F(25), F(48),
     * and F(94). Its concrete type is known before fetching its value. */
    _Static_assert(NUMBER_U32 == NUMBER_U16 + 2 && NUMBER_U64 == NUMBER_U16 + 4 &&
                       NUMBER_U128 == NUMBER_U16 + 6, "unsigned primitive kind spacing");
    number_kind_t kind = (number_kind_t)(NUMBER_U16 + 2 * ((n > 24) + (n > 47) + (n > 93)));
    __uint128_t first = n <= 93 ? fibonacci_words[n] : fibonacci_pairs[n - 94];
    return num_primitive_from_bits(kind, first);
}

static size_t lucas_combination(uint64_t *output, const uint64_t *a, size_t na,
                                const uint64_t *b, size_t nb, bool previous)
{
    size_t count = na > nb ? na : nb;
    int64_t carry = 0;
    for (size_t i = 0; i < count; ++i) {
        __int128 left = i < na ? a[i] : 0, right = i < nb ? b[i] : 0;
        __int128 value = previous ? 2 * left - right + carry : left + 2 * right + carry;
        output[i] = (uint64_t)value;
        carry = (int64_t)(value >> 64);
    }
    if (carry > 0)
        output[count++] = (uint64_t)carry;
    while (count && !output[count - 1])
        --count;
    return count;
}

/* Fibonacci neighbours satisfy a>=b>=0, so both Lucas combinations retain a's significant width. */
static pair_counts_t lucas_combinations(uint64_t *restrict current, uint64_t *restrict previous,
                                        const uint64_t *a, size_t na, const uint64_t *b, size_t nb)
{
    uint64_t current_carry = 0;
    int64_t previous_carry = 0;
    for (size_t i = 0; i < na; ++i) {
        uint64_t x = a[i], y = i < nb ? b[i] : 0;
        unsigned __int128 sum = (unsigned __int128)x + (unsigned __int128)2 * y + current_carry;
        __int128 difference = (__int128)2 * x - y + previous_carry;
        current[i] = (uint64_t)sum;
        previous[i] = (uint64_t)difference;
        current_carry = (uint64_t)(sum >> 64);
        previous_carry = (int64_t)(difference >> 64);
    }
    size_t nc = na, np = na;
    if (current_carry)
        current[nc++] = current_carry;
    if (previous_carry > 0)
        previous[np++] = (uint64_t)previous_carry;
    return (pair_counts_t){nc, np};
}

static int adjacent_values(unsigned long n, number_t *current, number_t *previous, bool lucas)
{
    if (!current || (previous && !num_integer_distinct_outputs(current, previous))) {
        errno = EINVAL;
        return -1;
    }
    unsigned remaining = 0;
    unsigned long prefix = n;
    while (prefix > 186) {
        prefix >>= 1;
        ++remaining;
    }
    __uint128_t first, second;
    native_pair(prefix, &first, &second);
    number_t now = {0}, before = {0};
    if (!remaining) {
        if (lucas && n <= 184) {
            now = num_integer_from_u128(first + 2 * second, false);
            if (previous)
                before = n ? num_integer_from_u128(2 * first - second, false) : num_create_from_long(-1);
        } else if (lucas) {
            uint64_t a[2], b[2], c[3], d[3];
            size_t na = store_pair(a, first), nb = store_pair(b, second);
            size_t nc = lucas_combination(c, a, na, b, nb, false);
            now = num_integer_from_words(c, nc, false);
            if (previous) {
                size_t nd = n ? lucas_combination(d, a, na, b, nb, true) : 0;
                before = n ? num_integer_from_words(d, nd, false) : num_create_from_long(-1);
            }
        } else {
            now = num_integer_from_u128(first, false);
            if (previous)
                before = num_integer_from_u128(second, false);
        }
    } else {
        size_t capacity = (n - n / 4) / 64 + 3, stride = capacity + 2;
        size_t limit = SIZE_MAX / sizeof(uint64_t);
        size_t scratch = capacity < NUMZ_SQUARE_RECURSIVE_WORDS ? 0 : numz_square_workspace_words(capacity);
        if (scratch == SIZE_MAX || stride > limit / 4 || scratch > limit - 4 * stride) {
            errno = EOVERFLOW;
            return -1;
        }
        size_t words = 4 * stride + scratch;
        uint64_t small[256], *storage = words <= 256 ? small : malloc(words * sizeof(*storage));
        if (!storage)
            return -1;
        uint64_t *a = storage, *b = a + stride, *c = b + stride, *d = c + stride;
        uint64_t *workspace = d + stride;
        size_t na = store_pair(a, first), nb = store_pair(b, second);
        for (unsigned i = remaining; i-- > 0;) {
            if (nb < na)
                b[nb] = 0;
            size_t nc = na < NUMZ_SQUARE_RECURSIVE_WORDS ? 2 * na - (numz_words_square(c, a, na) == 0) :
                                                                          numz_multiply_square(c, a, na, workspace);
            size_t nd = nb < NUMZ_SQUARE_RECURSIVE_WORDS ? 2 * nb - (numz_words_square(d, b, nb) == 0) :
                                                                          numz_multiply_square(d, b, nb, workspace);
            if (nd < nc)
                d[nd] = 0;
            pair_counts_t next = advance_pair(a, b, c, nc, d, (n >> i) & 1, prefix & 1);
            na = next.first;
            nb = next.second;
            prefix = (prefix << 1) | ((n >> i) & 1);
        }
        if (lucas) {
            if (previous) {
                pair_counts_t counts = lucas_combinations(c, d, a, na, b, nb);
                now = num_integer_from_words(c, counts.first, false);
                before = num_integer_from_words(d, counts.second, false);
            } else {
                size_t nc = lucas_combination(c, a, na, b, nb, false);
                now = num_integer_from_words(c, nc, false);
            }
        } else {
            now = num_integer_from_words(a, na, false);
            if (previous)
                before = num_integer_from_words(b, nb, false);
        }
        if (storage != small)
            free(storage);
    }
    if (!num_is_valid(now) || (previous && !num_is_valid(before))) {
        num_destroy(&now);
        num_destroy(&before);
        return -1;
    }
    if (num_is_valid(*current)) num_destroy(current);
    *current = now;
    if (previous) {
        if (num_is_valid(*previous)) num_destroy(previous);
        *previous = before;
    }
    return 0;
}

/* Expose both existing predecessor values, sharing native prefixes and all multiword squares. */
int numz_fibonacci_pair(unsigned long n, number_t *current, number_t *previous)
{
    if (!previous) {
        errno = EINVAL;
        return -1;
    }
    return adjacent_values(n, current, previous, false);
}

/* Construct only requested Lucas owners after the shared borrowed-span sequence calculation. */
int numz_lucas_values(unsigned long n, number_t *current, number_t *previous)
{
    if (!previous) {
        errno = EINVAL;
        return -1;
    }
    return adjacent_values(n, current, previous, true);
}

/* Return a single result directly; paired calls retain their transactional two-output interface. */
number_t numz_lucas(unsigned long n)
{
    unsigned long prefix = n;
    unsigned remaining = 0;
    while (prefix > 184 && !(prefix & 1)) {
        prefix >>= 1;
        ++remaining;
    }
    if (prefix <= 184) {
        __uint128_t first, second;
        native_pair(prefix, &first, &second);
        __uint128_t initial = first + 2 * second;
        if (!remaining) {
            return num_integer_from_u128(initial, false);
        }
        size_t stride = (n - n / 4) / 64 + 5, limit = SIZE_MAX / sizeof(uint64_t);
        size_t work = stride < NUMZ_SQUARE_RECURSIVE_WORDS ? 0 : numz_square_workspace_words(stride);
        if (work == SIZE_MAX || stride > limit / 2 || work > limit - 2 * stride) {
            errno = EOVERFLOW;
            return (number_t){0};
        }
        size_t count = 2 * stride + work;
        uint64_t small[256], *storage = count <= 256 ? small : malloc(count * sizeof(*storage));
        if (!storage)
            return (number_t){0};
        uint64_t *a = storage, *b = a + stride, *scratch = b + stride;
        size_t na = store_pair(a, initial);
        for (unsigned i = 0; i < remaining; ++i) {
            size_t nb = na < NUMZ_SQUARE_RECURSIVE_WORDS ? 2 * na - (numz_words_square(b, a, na) == 0) :
                                                                          numz_multiply_square(b, a, na, scratch);
            na = correct_odd(b, nb, !(prefix & 1));
            uint64_t *swap = a;
            a = b;
            b = swap;
            prefix <<= 1;
        }
        number_t result = num_integer_from_words(a, na, false);
        if (storage != small)
            free(storage);
        return result;
    }
    number_t result = {0};
    (void)adjacent_values(n, &result, NULL, true);
    return result;
}
