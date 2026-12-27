/**
 * @file numz_divide.c
 * @brief Exact quotient/remainder preparation, reciprocal blocks and controlled bounded division.
 *
 * Common native/portable orchestration uses borrowed scratch and publishes
 * owning exact quotients transactionally. Selected word and normalised
 * kernels remain separate backend entries. The finite backend also consumes a controlled short-quotient
 * enclosure; it must certify both rounding endpoints before accepting that approximation. The ordinary
 * integer quotient/remainder remains exact and does not use the bounded interface. Small word divisors
 * share exact half-word reciprocal reduction across both backends, including floating series recurrences.
 * Large bounded quotients retain exact higher blocks and recursively omit only the final low cross
 * products; their proved surplus stays inside the same finite-rounding enclosure.
 */
#include <errno.h>
#include <stdlib.h>
#include <string.h>
#if defined(MARS_NUMZ_SHORT_DIVIDE_NATIVE)
#include <cpuid.h>
#include <immintrin.h>
#endif

#include "number-t.h"
#define MARS_NUMBER_INTEGER_INTERNAL_ACCESS
#include "number_integer.h"
#define MARS_NUMZ_WORDS_INTERNAL_ACCESS
#include "numz_words.h"
#define MARS_NUMZ_MULTIPLY_INTERNAL_ACCESS
#include "numz_multiply.h"
#define MARS_NUMZ_SHIFT_INTERNAL_ACCESS
#include "numz_shift.h"
#define MARS_NUMZ_DIVIDE_INTERNAL_ACCESS
#include "numz_divide.h"

/* Directly indexed ceil(2^64/d), for every integer d from two through 256. */
static const uint64_t small_divisor_reciprocals[255] = {
    UINT64_C(0x8000000000000000), /* 2 */
    UINT64_C(0x5555555555555556), /* 3 */
    UINT64_C(0x4000000000000000), /* 4 */
    UINT64_C(0x3333333333333334), /* 5 */
    UINT64_C(0x2aaaaaaaaaaaaaab), /* 6 */
    UINT64_C(0x2492492492492493), /* 7 */
    UINT64_C(0x2000000000000000), /* 8 */
    UINT64_C(0x1c71c71c71c71c72), /* 9 */
    UINT64_C(0x199999999999999a), /* 10 */
    UINT64_C(0x1745d1745d1745d2), /* 11 */
    UINT64_C(0x1555555555555556), /* 12 */
    UINT64_C(0x13b13b13b13b13b2), /* 13 */
    UINT64_C(0x124924924924924a), /* 14 */
    UINT64_C(0x1111111111111112), /* 15 */
    UINT64_C(0x1000000000000000), /* 16 */
    UINT64_C(0x0f0f0f0f0f0f0f10), /* 17 */
    UINT64_C(0x0e38e38e38e38e39), /* 18 */
    UINT64_C(0x0d79435e50d79436), /* 19 */
    UINT64_C(0x0ccccccccccccccd), /* 20 */
    UINT64_C(0x0c30c30c30c30c31), /* 21 */
    UINT64_C(0x0ba2e8ba2e8ba2e9), /* 22 */
    UINT64_C(0x0b21642c8590b217), /* 23 */
    UINT64_C(0x0aaaaaaaaaaaaaab), /* 24 */
    UINT64_C(0x0a3d70a3d70a3d71), /* 25 */
    UINT64_C(0x09d89d89d89d89d9), /* 26 */
    UINT64_C(0x097b425ed097b426), /* 27 */
    UINT64_C(0x0924924924924925), /* 28 */
    UINT64_C(0x08d3dcb08d3dcb09), /* 29 */
    UINT64_C(0x0888888888888889), /* 30 */
    UINT64_C(0x0842108421084211), /* 31 */
    UINT64_C(0x0800000000000000), /* 32 */
    UINT64_C(0x07c1f07c1f07c1f1), /* 33 */
    UINT64_C(0x0787878787878788), /* 34 */
    UINT64_C(0x0750750750750751), /* 35 */
    UINT64_C(0x071c71c71c71c71d), /* 36 */
    UINT64_C(0x06eb3e45306eb3e5), /* 37 */
    UINT64_C(0x06bca1af286bca1b), /* 38 */
    UINT64_C(0x0690690690690691), /* 39 */
    UINT64_C(0x0666666666666667), /* 40 */
    UINT64_C(0x063e7063e7063e71), /* 41 */
    UINT64_C(0x0618618618618619), /* 42 */
    UINT64_C(0x05f417d05f417d06), /* 43 */
    UINT64_C(0x05d1745d1745d175), /* 44 */
    UINT64_C(0x05b05b05b05b05b1), /* 45 */
    UINT64_C(0x0590b21642c8590c), /* 46 */
    UINT64_C(0x0572620ae4c415ca), /* 47 */
    UINT64_C(0x0555555555555556), /* 48 */
    UINT64_C(0x05397829cbc14e5f), /* 49 */
    UINT64_C(0x051eb851eb851eb9), /* 50 */
    UINT64_C(0x0505050505050506), /* 51 */
    UINT64_C(0x04ec4ec4ec4ec4ed), /* 52 */
    UINT64_C(0x04d4873ecade304e), /* 53 */
    UINT64_C(0x04bda12f684bda13), /* 54 */
    UINT64_C(0x04a7904a7904a791), /* 55 */
    UINT64_C(0x0492492492492493), /* 56 */
    UINT64_C(0x047dc11f7047dc12), /* 57 */
    UINT64_C(0x0469ee58469ee585), /* 58 */
    UINT64_C(0x0456c797dd49c342), /* 59 */
    UINT64_C(0x0444444444444445), /* 60 */
    UINT64_C(0x04325c53ef368eb1), /* 61 */
    UINT64_C(0x0421084210842109), /* 62 */
    UINT64_C(0x0410410410410411), /* 63 */
    UINT64_C(0x0400000000000000), /* 64 */
    UINT64_C(0x03f03f03f03f03f1), /* 65 */
    UINT64_C(0x03e0f83e0f83e0f9), /* 66 */
    UINT64_C(0x03d226357e16ece6), /* 67 */
    UINT64_C(0x03c3c3c3c3c3c3c4), /* 68 */
    UINT64_C(0x03b5cc0ed7303b5d), /* 69 */
    UINT64_C(0x03a83a83a83a83a9), /* 70 */
    UINT64_C(0x039b0ad12073615b), /* 71 */
    UINT64_C(0x038e38e38e38e38f), /* 72 */
    UINT64_C(0x0381c0e070381c0f), /* 73 */
    UINT64_C(0x03759f22983759f3), /* 74 */
    UINT64_C(0x0369d0369d0369d1), /* 75 */
    UINT64_C(0x035e50d79435e50e), /* 76 */
    UINT64_C(0x03531dec0d4c77b1), /* 77 */
    UINT64_C(0x0348348348348349), /* 78 */
    UINT64_C(0x033d91d2a2067b24), /* 79 */
    UINT64_C(0x0333333333333334), /* 80 */
    UINT64_C(0x0329161f9add3c0d), /* 81 */
    UINT64_C(0x031f3831f3831f39), /* 82 */
    UINT64_C(0x03159721ed7e7535), /* 83 */
    UINT64_C(0x030c30c30c30c30d), /* 84 */
    UINT64_C(0x0303030303030304), /* 85 */
    UINT64_C(0x02fa0be82fa0be83), /* 86 */
    UINT64_C(0x02f149902f149903), /* 87 */
    UINT64_C(0x02e8ba2e8ba2e8bb), /* 88 */
    UINT64_C(0x02e05c0b81702e06), /* 89 */
    UINT64_C(0x02d82d82d82d82d9), /* 90 */
    UINT64_C(0x02d02d02d02d02d1), /* 91 */
    UINT64_C(0x02c8590b21642c86), /* 92 */
    UINT64_C(0x02c0b02c0b02c0b1), /* 93 */
    UINT64_C(0x02b9310572620ae5), /* 94 */
    UINT64_C(0x02b1da46102b1da5), /* 95 */
    UINT64_C(0x02aaaaaaaaaaaaab), /* 96 */
    UINT64_C(0x02a3a0fd5c5f02a4), /* 97 */
    UINT64_C(0x029cbc14e5e0a730), /* 98 */
    UINT64_C(0x0295fad40a57eb51), /* 99 */
    UINT64_C(0x028f5c28f5c28f5d), /* 100 */
    UINT64_C(0x0288df0cac5b3f5e), /* 101 */
    UINT64_C(0x0282828282828283), /* 102 */
    UINT64_C(0x027c45979c952050), /* 103 */
    UINT64_C(0x0276276276276277), /* 104 */
    UINT64_C(0x0270270270270271), /* 105 */
    UINT64_C(0x026a439f656f1827), /* 106 */
    UINT64_C(0x02647c69456217ed), /* 107 */
    UINT64_C(0x025ed097b425ed0a), /* 108 */
    UINT64_C(0x02593f69b02593f7), /* 109 */
    UINT64_C(0x0253c8253c8253c9), /* 110 */
    UINT64_C(0x024e6a171024e6a2), /* 111 */
    UINT64_C(0x024924924924924a), /* 112 */
    UINT64_C(0x0243f6f0243f6f03), /* 113 */
    UINT64_C(0x023ee08fb823ee09), /* 114 */
    UINT64_C(0x0239e0d5b450239f), /* 115 */
    UINT64_C(0x0234f72c234f72c3), /* 116 */
    UINT64_C(0x0230230230230231), /* 117 */
    UINT64_C(0x022b63cbeea4e1a1), /* 118 */
    UINT64_C(0x0226b90226b90227), /* 119 */
    UINT64_C(0x0222222222222223), /* 120 */
    UINT64_C(0x021d9ead7cd391fc), /* 121 */
    UINT64_C(0x02192e29f79b4759), /* 122 */
    UINT64_C(0x0214d0214d0214d1), /* 123 */
    UINT64_C(0x0210842108421085), /* 124 */
    UINT64_C(0x020c49ba5e353f7d), /* 125 */
    UINT64_C(0x0208208208208209), /* 126 */
    UINT64_C(0x0204081020408103), /* 127 */
    UINT64_C(0x0200000000000000), /* 128 */
    UINT64_C(0x01fc07f01fc07f02), /* 129 */
    UINT64_C(0x01f81f81f81f81f9), /* 130 */
    UINT64_C(0x01f44659e4a42716), /* 131 */
    UINT64_C(0x01f07c1f07c1f07d), /* 132 */
    UINT64_C(0x01ecc07b301ecc08), /* 133 */
    UINT64_C(0x01e9131abf0b7673), /* 134 */
    UINT64_C(0x01e573ac901e573b), /* 135 */
    UINT64_C(0x01e1e1e1e1e1e1e2), /* 136 */
    UINT64_C(0x01de5d6e3f8868a5), /* 137 */
    UINT64_C(0x01dae6076b981daf), /* 138 */
    UINT64_C(0x01d77b654b82c33a), /* 139 */
    UINT64_C(0x01d41d41d41d41d5), /* 140 */
    UINT64_C(0x01d0cb58f6ec0744), /* 141 */
    UINT64_C(0x01cd85689039b0ae), /* 142 */
    UINT64_C(0x01ca4b3055ee1911), /* 143 */
    UINT64_C(0x01c71c71c71c71c8), /* 144 */
    UINT64_C(0x01c3f8f01c3f8f02), /* 145 */
    UINT64_C(0x01c0e070381c0e08), /* 146 */
    UINT64_C(0x01bdd2b899406f75), /* 147 */
    UINT64_C(0x01bacf914c1bacfa), /* 148 */
    UINT64_C(0x01b7d6c3dda338b3), /* 149 */
    UINT64_C(0x01b4e81b4e81b4e9), /* 150 */
    UINT64_C(0x01b2036406c80d91), /* 151 */
    UINT64_C(0x01af286bca1af287), /* 152 */
    UINT64_C(0x01ac5701ac5701ad), /* 153 */
    UINT64_C(0x01a98ef606a63bd9), /* 154 */
    UINT64_C(0x01a6d01a6d01a6d1), /* 155 */
    UINT64_C(0x01a41a41a41a41a5), /* 156 */
    UINT64_C(0x01a16d3f97a4b01b), /* 157 */
    UINT64_C(0x019ec8e951033d92), /* 158 */
    UINT64_C(0x019c2d14ee4a101a), /* 159 */
    UINT64_C(0x019999999999999a), /* 160 */
    UINT64_C(0x01970e4f80cb8728), /* 161 */
    UINT64_C(0x01948b0fcd6e9e07), /* 162 */
    UINT64_C(0x01920fb49d0e228e), /* 163 */
    UINT64_C(0x018f9c18f9c18f9d), /* 164 */
    UINT64_C(0x018d3018d3018d31), /* 165 */
    UINT64_C(0x018acb90f6bf3a9b), /* 166 */
    UINT64_C(0x01886e5f0abb049a), /* 167 */
    UINT64_C(0x0186186186186187), /* 168 */
    UINT64_C(0x0183c977ab2bedd3), /* 169 */
    UINT64_C(0x0181818181818182), /* 170 */
    UINT64_C(0x017f405fd017f406), /* 171 */
    UINT64_C(0x017d05f417d05f42), /* 172 */
    UINT64_C(0x017ad2208e0ecc36), /* 173 */
    UINT64_C(0x0178a4c8178a4c82), /* 174 */
    UINT64_C(0x01767dce434a9b11), /* 175 */
    UINT64_C(0x01745d1745d1745e), /* 176 */
    UINT64_C(0x01724287f46debc1), /* 177 */
    UINT64_C(0x01702e05c0b81703), /* 178 */
    UINT64_C(0x016e1f76b4337c6d), /* 179 */
    UINT64_C(0x016c16c16c16c16d), /* 180 */
    UINT64_C(0x016a13cd15372905), /* 181 */
    UINT64_C(0x0168168168168169), /* 182 */
    UINT64_C(0x01661ec6a5122f91), /* 183 */
    UINT64_C(0x01642c8590b21643), /* 184 */
    UINT64_C(0x01623fa7701623fb), /* 185 */
    UINT64_C(0x0160581605816059), /* 186 */
    UINT64_C(0x015e75bb8d015e76), /* 187 */
    UINT64_C(0x015c9882b9310573), /* 188 */
    UINT64_C(0x015ac056b015ac06), /* 189 */
    UINT64_C(0x0158ed2308158ed3), /* 190 */
    UINT64_C(0x01571ed3c506b39b), /* 191 */
    UINT64_C(0x0155555555555556), /* 192 */
    UINT64_C(0x015390948f40fead), /* 193 */
    UINT64_C(0x0151d07eae2f8152), /* 194 */
    UINT64_C(0x0150150150150151), /* 195 */
    UINT64_C(0x014e5e0a72f05398), /* 196 */
    UINT64_C(0x014cab88725af6e8), /* 197 */
    UINT64_C(0x014afd6a052bf5a9), /* 198 */
    UINT64_C(0x0149539e3b2d066f), /* 199 */
    UINT64_C(0x0147ae147ae147af), /* 200 */
    UINT64_C(0x01460cbc7f5cf9a2), /* 201 */
    UINT64_C(0x01446f86562d9faf), /* 202 */
    UINT64_C(0x0142d6625d51f86f), /* 203 */
    UINT64_C(0x0141414141414142), /* 204 */
    UINT64_C(0x013fb013fb013fb1), /* 205 */
    UINT64_C(0x013e22cbce4a9028), /* 206 */
    UINT64_C(0x013c995a47babe75), /* 207 */
    UINT64_C(0x013b13b13b13b13c), /* 208 */
    UINT64_C(0x013991c2c187f634), /* 209 */
    UINT64_C(0x0138138138138139), /* 210 */
    UINT64_C(0x013698df3de0747a), /* 211 */
    UINT64_C(0x013521cfb2b78c14), /* 212 */
    UINT64_C(0x0133ae45b57bcb1f), /* 213 */
    UINT64_C(0x01323e34a2b10bf7), /* 214 */
    UINT64_C(0x0130d190130d1902), /* 215 */
    UINT64_C(0x012f684bda12f685), /* 216 */
    UINT64_C(0x012e025c04b80971), /* 217 */
    UINT64_C(0x012c9fb4d812c9fc), /* 218 */
    UINT64_C(0x012b404ad012b405), /* 219 */
    UINT64_C(0x0129e4129e4129e5), /* 220 */
    UINT64_C(0x01288b01288b0129), /* 221 */
    UINT64_C(0x0127350b88127351), /* 222 */
    UINT64_C(0x0125e22708092f12), /* 223 */
    UINT64_C(0x0124924924924925), /* 224 */
    UINT64_C(0x0123456789abcdf1), /* 225 */
    UINT64_C(0x0121fb78121fb782), /* 226 */
    UINT64_C(0x0120b470c67c0d89), /* 227 */
    UINT64_C(0x011f7047dc11f705), /* 228 */
    UINT64_C(0x011e2ef3b3fb8745), /* 229 */
    UINT64_C(0x011cf06ada2811d0), /* 230 */
    UINT64_C(0x011bb4a4046ed291), /* 231 */
    UINT64_C(0x011a7b9611a7b962), /* 232 */
    UINT64_C(0x0119453808ca29c1), /* 233 */
    UINT64_C(0x0118118118118119), /* 234 */
    UINT64_C(0x0116e0689427378f), /* 235 */
    UINT64_C(0x0115b1e5f75270d1), /* 236 */
    UINT64_C(0x011485f0e0acd3b7), /* 237 */
    UINT64_C(0x01135c81135c8114), /* 238 */
    UINT64_C(0x0112358e75d30337), /* 239 */
    UINT64_C(0x0111111111111112), /* 240 */
    UINT64_C(0x010fef010fef0110), /* 241 */
    UINT64_C(0x010ecf56be69c8fe), /* 242 */
    UINT64_C(0x010db20a88f4695a), /* 243 */
    UINT64_C(0x010c9714fbcda3ad), /* 244 */
    UINT64_C(0x010b7e6ec259dc7a), /* 245 */
    UINT64_C(0x010a6810a6810a69), /* 246 */
    UINT64_C(0x010953f390109540), /* 247 */
    UINT64_C(0x0108421084210843), /* 248 */
    UINT64_C(0x01073260a47f7c67), /* 249 */
    UINT64_C(0x010624dd2f1a9fbf), /* 250 */
    UINT64_C(0x0105197f7d734042), /* 251 */
    UINT64_C(0x0104104104104105), /* 252 */
    UINT64_C(0x0103091b51f5e1a5), /* 253 */
    UINT64_C(0x0102040810204082), /* 254 */
    UINT64_C(0x0101010101010102), /* 255 */
    UINT64_C(0x0100000000000000), /* 256 */
};

/* In radix 2^32, x=r*2^32+digit is below d*2^32. Multiplication by ceil(2^64/d)
 * overestimates x/d by less than d/2^32. Since d<2^16, that is strictly below 1/d,
 * the distance of every non-integral quotient from its next integer. Integral quotients
 * also remain unchanged by an error below one. Both quotient digits are therefore exact. */
uint64_t numz_divide_small_span(uint64_t *quotient, const uint64_t *dividend, size_t count, uint64_t divisor)
{
    uint64_t reciprocal = divisor <= 256 ? small_divisor_reciprocals[divisor - 2] : UINT64_MAX / divisor + 1;
    uint64_t remainder = 0;
    for (size_t i = count; i-- > 0;) {
        uint64_t word = dividend[i], pair = (remainder << 32) | (word >> 32);
        uint64_t high = (uint64_t)(((unsigned __int128)pair * reciprocal) >> 64);
        remainder = pair - high * divisor;
        pair = (remainder << 32) | (word & UINT64_C(0xffffffff));
        uint64_t low = (uint64_t)(((unsigned __int128)pair * reciprocal) >> 64);
        remainder = pair - low * divisor;
        quotient[i] = high << 32 | low;
    }
    return remainder;
}

/* Reuse the integer digit kernel without exposing its private result declaration to floating callers. */
number_digit_division_t num_integer_divide_digit(uint64_t high, uint64_t low, uint64_t divisor)
{
    return numz_divide_digit(high, low, divisor);
}

/* Share the selected bounded pair kernel without exposing integer-owner storage to other backends. */
size_t num_integer_divide_pair_words(uint64_t *quotient, uint64_t *remainder, const uint64_t *input,
                                      size_t count, unsigned __int128 divisor)
{
    return numz_divide_pair_words(quotient, remainder, input, count, divisor);
}

/*
 * Prepare and recover scratch spans around the selected exact multiword division kernel.
 *
 * Both inputs are copied and normalised before either output is written. The
 * selected native or independent C kernel reduces the scratch dividend in
 * place; this common layer recovers and normalises both exact results. The
 * owner retains scratch capacity, so warmed division performs no allocation.
 * Word divisors and exact powers of two use their owning fast paths. Normalisation
 * shares the bounded word-shift kernels; already normalised inputs require only
 * copies, with no shift-by-zero loop.
 * These kernels use exact integer arithmetic throughout.
 */
static size_t normalised_count(const uint64_t *words, size_t count)
{
    while (count && !words[count - 1])
        --count;
    return count;
}

#if defined(MARS_NUMZ_SHORT_DIVIDE_NATIVE)
typedef void (*normalised_division_t)(uint64_t *, uint64_t *, size_t, const uint64_t *, size_t);

/* Gracemont measurements favour the single-carry schedule across the checked divisor widths. */
static bool normalised_prefers_single_carry(void)
{
    unsigned signature, ebx, ecx, edx;
    if (!__builtin_cpu_is("intel") || !__get_cpuid(1, &signature, &ebx, &ecx, &edx)) return false;
    unsigned family = signature >> 8 & 15;
    unsigned model = (signature >> 4 & 15) | (signature >> 12 & 240);
    return family == 6 && model == 0xbe;
}

/* Resolve the exact subtraction kernel once; unsupported CPUs retain baseline instructions. */
static normalised_division_t normalised_division_resolve(void)
{
    __builtin_cpu_init();
    if (!__builtin_cpu_supports("bmi2")) return numz_divide_normalised_x86_64;
    if (__builtin_cpu_supports("adx") && !normalised_prefers_single_carry()) return numz_divide_normalised_adx;
    return numz_divide_normalised_bmi2;
}

/* Native entries share exact prefix estimates, correction and quotient publication. */
void numz_divide_normalised(uint64_t *, uint64_t *, size_t, const uint64_t *, size_t)
    __attribute__((ifunc("normalised_division_resolve")));
#endif

/* Consume both scratch copies before publishing either aliased result. */
size_t numz_divide_magnitudes(uint64_t *quotient, uint64_t *remainder,
                              const uint64_t *dividend, size_t dividend_count,
                              const uint64_t *divisor, size_t divisor_count,
                              uint64_t *workspace, size_t *remainder_count)
{
    uint64_t *u = workspace;
    uint64_t *v = u + dividend_count + 1;
    unsigned shift = (unsigned)__builtin_clzll(divisor[divisor_count - 1]);
    if (shift) {
        u[dividend_count] = numz_shift_left_words(u, dividend, dividend_count, shift);
        numz_shift_left_words(v, divisor, divisor_count, shift);
    } else {
        memcpy(u, dividend, dividend_count * sizeof(*u));
        memcpy(v, divisor, divisor_count * sizeof(*v));
        u[dividend_count] = 0;
    }
    v[divisor_count] = 0;
    numz_divide_normalised(quotient, u, dividend_count, v, divisor_count);
    if (shift)
        numz_shift_right_words_discard(remainder, u, divisor_count, shift);
    else
        memcpy(remainder, u, divisor_count * sizeof(*remainder));
    *remainder_count = normalised_count(remainder, divisor_count);
    return normalised_count(quotient, dividend_count - divisor_count + 1);
}

/* Prepared finite scratch can enter the same bounded digit kernel without another copy or allocation. */
size_t num_integer_divide_normalised_words(uint64_t *quotient, uint64_t *dividend, size_t count,
                                            const uint64_t *divisor, size_t divisor_count)
{
    numz_divide_normalised(quotient, dividend, count, divisor, divisor_count);
    return normalised_count(quotient, count - divisor_count + 1);
}

/* Drop at most n-j-1 low divisor words at digit j, always keeping the highest two.
 * This removes only positive subtrahends, so the resulting quotient is an upper bound.
 * Each omitted product is below B^n, B=2^64. There are count-n+1 steps and D>=B^n/2;
 * the quotient surplus is therefore below 2*(count-n+1). Exact prefix division keeps the final
 * residual below D. A prefix becoming shorter may produce a digit B: propagate that carry into
 * the preceding quotient rather than wrapping a word. The native final digit uses a lower reciprocal
 * estimate with deficit below four, then adds four to retain an upper quotient. The controlled bound
 * includes those four units on both backends. No discarded product is used to guess rounding. */
#if defined(MARS_NUMZ_SHORT_DIVIDE_NATIVE)
typedef size_t (*bounded_division_t)(uint64_t *, uint64_t *, size_t, const uint64_t *, size_t);

/* Resolve once during native loading; neither arithmetic nor unsupported processors execute BMI2. */
static bounded_division_t bounded_division_resolve(void)
{
    __builtin_cpu_init();
    return __builtin_cpu_supports("bmi2") ? numz_divide_bounded_bmi2 : numz_divide_bounded_x86_64;
}

/* Both native entries preserve the same complete controlled quotient enclosure. */
size_t num_integer_divide_bounded_words(uint64_t *, uint64_t *, size_t, const uint64_t *, size_t)
    __attribute__((ifunc("bounded_division_resolve")));
#else
size_t num_integer_divide_bounded_words(uint64_t *quotient, uint64_t *u, size_t count,
                                       const uint64_t *v, size_t n)
{
    if (n >= 48 && count - n >= 24)
        return numz_divide_bounded_recursive(quotient, u, count, v, n);
    size_t digits = count - n + 1;
    /* Descending publication writes every ordinary digit before a lower digit can carry into it. */
    quotient[digits] = 0;
    for (size_t offset = digits; offset; --offset) {
        size_t j = offset - 1, drop = j < n ? n - j - 1 : 0;
        if (drop > n - 2)
            drop = n - 2;
        size_t start = j + drop, length = n - drop;
        const uint64_t *prefix = v + drop;
        uint64_t high = prefix[length - 1];
        if (u[start + length] >= high) {
            int order = 0;
            for (size_t i = length; !order && i-- > 0;)
                order = (u[start + i + 1] > prefix[i]) - (u[start + i + 1] < prefix[i]);
            if (order >= 0) {
                (void)num_integer_accumulate_words(u + start + 1, prefix, length, true);
                size_t i = j + 1;
                while (!++quotient[i])
                    ++i;
            }
        }
        uint64_t guess;
        unsigned __int128 residual;
        if (u[start + length] == high) {
            guess = UINT64_MAX;
            residual = (unsigned __int128)u[start + length - 1] + high;
        } else {
            numz_digit_division_t trial = numz_divide_digit(u[start + length], u[start + length - 1], high);
            guess = trial.quotient;
            residual = trial.remainder;
        }
        while (residual <= UINT64_MAX && (unsigned __int128)guess * prefix[length - 2] >
               (residual << 64) + u[start + length - 2]) {
            --guess;
            residual += high;
        }
        uint64_t borrow = 0;
        for (size_t i = 0; i < length; ++i) {
            unsigned __int128 product = (unsigned __int128)guess * prefix[i] + borrow;
            uint64_t low = (uint64_t)product, original = u[start + i];
            u[start + i] = original - low;
            borrow = (uint64_t)(product >> 64) + (original < low);
        }
        bool overestimated = u[start + length] < borrow;
        u[start + length] -= borrow;
        if (overestimated) {
            --guess;
            u[start + length] += num_integer_accumulate_words(u + start, prefix, length, false);
        }
        quotient[j] = guess;
    }
    return normalised_count(quotient, digits + 1);
}
#endif

/* Finite callers share the exact selected division kernels without constructing owning integers. */
size_t num_integer_divide_words(uint64_t *quotient, uint64_t *remainder,
                                const number_integer_view_t *dividend, const number_integer_view_t *divisor)
{
    if (!dividend || !divisor || !divisor->count || !divisor->words || !remainder ||
        !divisor->words[divisor->count - 1] || (dividend->count && (!dividend->words ||
        !dividend->words[dividend->count - 1])) || (dividend->count >= divisor->count && !quotient)) {
        errno = EINVAL;
        return SIZE_MAX;
    }
    size_t na = dividend->count, nb = divisor->count;
    if (nb > SIZE_MAX / sizeof(uint64_t) - 2 || na > SIZE_MAX / sizeof(uint64_t) - nb - 2) {
        errno = EOVERFLOW;
        return SIZE_MAX;
    }
    memset(remainder, 0, nb * sizeof(*remainder));
    if (na < nb) {
        if (na)
            memcpy(remainder, dividend->words, na * sizeof(*remainder));
        return 0;
    }
    if (nb == 1) {
        numz_word_division_t divided = numz_words_div_word(quotient, dividend->words, na, divisor->words[0]);
        remainder[0] = divided.remainder;
        return divided.quotient_count;
    }
    if (nb == 2)
        return numz_divide_pair_words(quotient, remainder, dividend->words, na,
                                       divisor->words[0] | (unsigned __int128)divisor->words[1] << 64);
    numz_divide_plan_t plan = numz_divide_plan(na, nb);
    size_t slots = plan.workspace_words;
    if (slots > SIZE_MAX / sizeof(uint64_t)) {
        errno = EOVERFLOW;
        return SIZE_MAX;
    }
    uint64_t local[256], *scratch = slots <= 256 ? local : malloc(slots * sizeof(uint64_t));
    if (!scratch)
        return SIZE_MAX;
    size_t unused;
    size_t count = plan.execute(quotient, remainder, dividend->words, na, divisor->words, nb, scratch, &unused);
    if (scratch != local)
        free(scratch);
    return count;
}

/*
 * Independent exact pair reduction using a caller-prepared reciprocal.
 *
 * With B=2^64 and normalised divisor D, precompute M=floor((B^3-1)/D),
 * whose leading digit is one. For N=r*B^2+a*B+b with r<D, the high two
 * digits of N*M/B^3 underestimate floor(N/D) by at most one: the reciprocal
 * error is at most one and N<B^3. One exact product subtraction and at most
 * one correction therefore produce two quotient digits and the next remainder.
 * Six independent word products form the retained product columns; the low
 * columns are discarded only after their carry has been included. Inputs are
 * normalised on demand, without scratch allocation or a separate copy pass.
 * The owning backend consumes any odd prefix and supplies an immutable numeric
 * descriptor; this even-span loop performs no division or runtime-helper calls.
 * Equal reciprocal digits make three pairs of those products identical, so
 * that numerical class requires only three products for the same exact estimate.
 * Repeated fixed-divisor remainder queries reuse the same pair reducer without
 * quotient storage; a one-digit prefix handles odd lengths exactly.
 */
typedef struct {
    uint64_t low, high, remainder;
} digit_pair_t;

static digit_pair_t reduce_pair(uint64_t high, uint64_t middle, uint64_t low,
                                uint64_t divisor, uint64_t inverse_high, uint64_t inverse_low)
{
    uint64_t carry = (uint64_t)(((__uint128_t)low * inverse_low) >> 64);
    __uint128_t a = (__uint128_t)low * inverse_high;
    __uint128_t b = (__uint128_t)middle * inverse_low;
    __uint128_t column = (__uint128_t)(uint64_t)a + (uint64_t)b + carry;
    column = (column >> 64) + (a >> 64) + (b >> 64) + low;
    a = (__uint128_t)middle * inverse_high;
    b = (__uint128_t)high * inverse_low;
    column += (uint64_t)a;
    column += (uint64_t)b;
    column = (column >> 64) + (a >> 64) + (b >> 64) + middle;
    a = (__uint128_t)high * inverse_high;
    column += (uint64_t)a;
    uint64_t q_low = (uint64_t)column;
    uint64_t q_high = (uint64_t)((column >> 64) + (a >> 64) + high);
    __uint128_t product = (__uint128_t)q_low * divisor;
    uint64_t r_low = low - (uint64_t)product;
    uint64_t r_high = middle - (uint64_t)(product >> 64) - q_high * divisor - (low < (uint64_t)product);
    if (r_high || r_low >= divisor) {
        r_low -= divisor;
        ++q_low;
        q_high += q_low == 0;
    }
    digit_pair_t result = {q_low, q_high, r_low};
    return result;
}

/* The lower reciprocal underestimates a sum below 2^63 by at most one quotient unit. */
static uint64_t small_prepared_remainder(uint64_t sum, uint32_t divisor, uint64_t reciprocal)
{
    uint64_t quotient = (uint64_t)(((unsigned __int128)sum * reciprocal) >> 64);
    uint64_t remainder = sum - quotient * divisor;
    return remainder >= divisor ? remainder - divisor : remainder;
}

/* At most sixteen half-word products sum below 2^63, independently of their order. */
#if defined(MARS_NUMZ_SHORT_DIVIDE_NATIVE)
static uint64_t small_prepared_scalar(const uint64_t *words, size_t count, uint32_t divisor,
                                      const uint32_t *powers, uint64_t reciprocal)
#else
uint64_t numz_remainder_small_prepared(const uint64_t *words, size_t count, uint32_t divisor,
                                      const uint32_t *powers, uint64_t reciprocal)
#endif
{
    uint64_t sum = 0;
    for (size_t i = 0; i < count; ++i) {
        sum += (uint64_t)(uint32_t)words[i] * powers[2 * i];
        sum += (words[i] >> 32) * powers[2 * i + 1];
    }
    return small_prepared_remainder(sum, divisor, reciprocal);
}

#if defined(MARS_NUMZ_SHORT_DIVIDE_NATIVE)
/* Each four-word packet has separate even/odd half-word products; no lane can overflow. */
static __attribute__((target("avx2"))) uint64_t small_prepared_vector(const uint64_t *words, size_t count,
    uint32_t divisor, const uint32_t *powers, uint64_t reciprocal)
{
    if (count < 4) return small_prepared_scalar(words, count, divisor, powers, reciprocal);
    __m256i sums = _mm256_setzero_si256();
    size_t i = 0;
    for (; i + 4 <= count; i += 4) {
        __m256i input = _mm256_loadu_si256((const __m256i *)(words + i));
        __m256i factors = _mm256_loadu_si256((const __m256i *)(powers + 2 * i));
        sums = _mm256_add_epi64(sums, _mm256_mul_epu32(input, factors));
        sums = _mm256_add_epi64(sums,
            _mm256_mul_epu32(_mm256_srli_epi64(input, 32), _mm256_srli_epi64(factors, 32)));
    }
    __m128i pair = _mm_add_epi64(_mm256_castsi256_si128(sums), _mm256_extracti128_si256(sums, 1));
    uint64_t sum = (uint64_t)_mm_cvtsi128_si64(_mm_add_epi64(pair, _mm_srli_si128(pair, 8)));
    for (; i < count; ++i) {
        sum += (uint64_t)(uint32_t)words[i] * powers[2 * i];
        sum += (words[i] >> 32) * powers[2 * i + 1];
    }
    return small_prepared_remainder(sum, divisor, reciprocal);
}

typedef uint64_t (*small_prepared_kernel_t)(const uint64_t *, size_t, uint32_t, const uint32_t *, uint64_t);

static small_prepared_kernel_t small_prepared_resolve(void)
{
    __builtin_cpu_init();
    return __builtin_cpu_supports("avx2") ? small_prepared_vector : small_prepared_scalar;
}

/* Loader selection preserves the same bounded exact reduction on CPUs without vector instructions. */
uint64_t numz_remainder_small_prepared(const uint64_t *, size_t, uint32_t, const uint32_t *, uint64_t)
    __attribute__((ifunc("small_prepared_resolve")));
#endif

/* Reuse the exact pair reduction when a fixed divisor is tested against many magnitudes. */
uint64_t numz_remainder_prepared_words(const uint64_t *input, size_t count,
                                      const numz_word_reciprocal_t *reciprocal)
{
    if (!count)
        return 0;
    unsigned shift = (unsigned)reciprocal->shift;
    uint64_t d = reciprocal->divisor, rest = shift ? input[count - 1] >> (64 - shift) : 0;
    if (count & 1) {
        size_t i = --count;
        uint64_t low = input[i];
        if (shift)
            low = (low << shift) | (i ? input[i - 1] >> (64 - shift) : 0);
        unsigned __int128 estimate = (unsigned __int128)rest * reciprocal->inverse_high;
        estimate += ((unsigned __int128)(rest + 1) << 64) | low;
        uint64_t remainder = low - (uint64_t)(estimate >> 64) * d;
        if (remainder > (uint64_t)estimate)
            remainder += d;
        if (remainder >= d)
            remainder -= d;
        rest = remainder;
    }
    while (count) {
        count -= 2;
        uint64_t high = input[count + 1], low = input[count];
        if (shift) {
            high = (high << shift) | (low >> (64 - shift));
            low = (low << shift) | (count ? input[count - 1] >> (64 - shift) : 0);
        }
        rest = reduce_pair(rest, high, low, d, reciprocal->inverse_high, reciprocal->inverse_low).remainder;
    }
    return rest >> shift;
}

/* Consume the borrowed unread suffix before publishing either returned scalar. */
numz_word_division_t numz_divide_prepared_pairs(uint64_t *output, const uint64_t *input, size_t count,
                                               size_t remaining_count, uint64_t prefix,
                                               const numz_word_reciprocal_t *reciprocal)
{
    if (!remaining_count) {
        numz_word_division_t result = {count ? count - (output[count - 1] == 0) : 0, prefix};
        return result;
    }
    unsigned shift = (unsigned)reciprocal->shift;
    uint64_t d = reciprocal->divisor;
    uint64_t inverse_high = reciprocal->inverse_high;
    uint64_t inverse_low = reciprocal->inverse_low;
    uint64_t rest = shift ? (prefix << shift) | (input[remaining_count - 1] >> (64 - shift)) : prefix;
    size_t remaining = remaining_count;
    while (remaining >= 2) {
        remaining -= 2;
        uint64_t upper = input[remaining + 1];
        uint64_t lower = input[remaining];
        if (shift) {
            upper = (upper << shift) | (lower >> (64 - shift));
            lower = (lower << shift) | (remaining ? input[remaining - 1] >> (64 - shift) : 0);
        }
        digit_pair_t pair = inverse_high == inverse_low
            ? reduce_pair(rest, upper, lower, d, inverse_high, inverse_high)
            : reduce_pair(rest, upper, lower, d, inverse_high, inverse_low);
        output[remaining + 1] = pair.high;
        output[remaining] = pair.low;
        rest = pair.remainder;
    }
    numz_word_division_t result = {count - (output[count - 1] == 0), rest >> shift};
    return result;
}

/*
 * Exact divide-and-conquer quotient blocks for large unsigned magnitudes.
 *
 * Quotient blocks use the divisor's actual length, including unequal halves.
 * A prefix division supplies a bounded trial block; multiplying only the omitted
 * low divisor words completes its remainder. This avoids padding, moving input
 * blocks and repeatedly clearing already-consumed high words.
 * Multiplication and base division use the existing independent kernels. Inputs
 * are copied before output is published. Normalisation shares the bounded word
 * shifts with ordinary division. All temporary storage is caller-owned.
 */
/* Short normalised blocks retain the ordinary exact quotient-digit kernel. */
enum { NUMZ_DIVIDE_RECURSIVE_LEAF = 16 };

/* Prepared root quotients retain exact higher remainders and at most two surplus units per level. */
size_t numz_divide_bounded_surplus(size_t count, size_t divisor_count)
{
    size_t digits = count - divisor_count + 1;
    if (divisor_count < 48 || count - divisor_count < 24)
        return 2 * (digits + 1) + 4;
    size_t block = digits < divisor_count ? digits : divisor_count;
    if (block <= 8)
        return 0;
    size_t surplus = block < divisor_count ? 2 : 0;
    while (block > NUMZ_DIVIDE_RECURSIVE_LEAF) {
        block -= block / 3;
        surplus += 2;
    }
    return surplus;
}

static size_t block_length(size_t count)
{
    size_t n = 1;
    while (n < count) {
        if (n > SIZE_MAX / 2)
            return SIZE_MAX;
        n *= 2;
    }
    return n;
}

/* Include copied inputs, one quotient block, its remainder and every recursive product. */
size_t numz_divide_recursive_storage_words(size_t count)
{
    size_t n = block_length(count), limit = SIZE_MAX / sizeof(uint64_t);
    if (n == SIZE_MAX || n > (limit - 8) / 10)
        return SIZE_MAX;
    size_t base = count + 9 * n + 8;
    size_t product = numz_multiply_workspace_words(n / 2, n / 2);
    return product == SIZE_MAX || product > limit - base ? SIZE_MAX : base + product;
}

/* Remove the copied numerator, denominator and carry word from the existing complete-frame bound. */
size_t numz_divide_blocks_storage_words(size_t count)
{
    size_t complete = numz_divide_recursive_storage_words(count);
    return complete == SIZE_MAX ? SIZE_MAX : complete - count - block_length(count) - 1;
}

static int compare(const uint64_t *a, const uint64_t *b, size_t n)
{
    while (n--) {
        if (a[n] != b[n])
            return a[n] > b[n] ? 1 : -1;
    }
    return 0;
}

static void divide_block(uint64_t *q, uint64_t *u, const uint64_t *v, size_t n, size_t k, uint64_t *scratch);

/* Divide exactly two n-word blocks; return the possible extra quotient bit. */
static uint64_t divide_balanced(uint64_t *q, uint64_t *u, const uint64_t *v, size_t n, uint64_t *scratch)
{
    uint64_t high = compare(u + n, v, n) >= 0;
    if (high)
        (void)numz_words_sub_inplace(u + n, v, n);
    if (n <= NUMZ_DIVIDE_RECURSIVE_LEAF) {
        numz_divide_normalised(q, u, 2 * n - 1, v, n);
    } else {
        size_t low = n / 2, upper = n - low;
        divide_block(q + low, u + low, v, n, upper, scratch);
        divide_block(q, u, v, n, low, scratch);
    }
    return high;
}

/* The upper n words are below v. A k-word prefix quotient can overestimate
 * only by a bounded amount; exact cross products and add-backs certify it. */
static void divide_block(uint64_t *q, uint64_t *u, const uint64_t *v, size_t n, size_t k, uint64_t *scratch)
{
    if (n <= NUMZ_DIVIDE_RECURSIVE_LEAF || k <= 8) {
        numz_divide_normalised(q, u, n + k - 1, v, n);
        return;
    }
    size_t omitted = n - k;
    if (!omitted) {
        (void)divide_balanced(q, u, v, n, scratch);
        return;
    }
    uint64_t *product = scratch, *child = product + n;
    uint64_t high = divide_balanced(q, u + omitted, v + omitted, k, child);
    size_t nq = normalised_count(q, k), nv = normalised_count(v, omitted);
    size_t used = numz_multiply_words(product, q, nq, v, nv, child);
    memset(product + used, 0, (n - used) * sizeof(*product));
    uint64_t deficit = numz_words_sub_inplace(u, product, n);
    if (high)
        deficit += numz_words_sub_inplace(u + k, v, omitted);
    while (deficit) {
        size_t i = 0;
        while (i < k && !q[i])
            q[i++] = UINT64_MAX;
        if (i < k)
            --q[i];
        else
            --high;
        deficit -= numz_words_add(u, u, v, n);
    }
}

/* Propagate a bounded low-block overflow without reading beyond the enclosing quotient. */
static uint64_t quotient_carry(uint64_t *q, size_t start, size_t count, uint64_t carry)
{
    while (carry && start < count) {
        uint64_t before = q[start];
        q[start++] += carry;
        carry = q[start - 1] < before;
    }
    return carry;
}

static uint64_t divide_balanced_upper(uint64_t *q, uint64_t *u, const uint64_t *v,
                                      size_t n, uint64_t *scratch);

typedef uint64_t (*bounded_prefix_t)(uint64_t *, uint64_t *, const uint64_t *, size_t, uint64_t *);

/* For a k-word quotient and D=d*B^(n-k)+tail, omitting the lower input and divisor
 * words produces an upper estimate at most two above the exact floor. The leading
 * d is normalised and the exact quotient is below B^k. Even an estimate B^k or
 * B^k+1 remains within two; its high word is returned rather than discarded.
 * Each bounded child retains its complete cross-product surplus. No omitted remainder is used. */
static uint64_t divide_block_upper(uint64_t *q, uint64_t *u, const uint64_t *v,
                                   size_t n, size_t k, uint64_t *scratch, bounded_prefix_t evaluate)
{
    if (k <= 8) {
        numz_divide_normalised(q, u, n + k - 1, v, n);
        return 0;
    }
    size_t omitted = n - k;
    return evaluate(q, u + omitted, v + omitted, k, scratch);
}

/* Roots benefit from the tighter surplus even when a less complete remainder would be cheaper. */
static uint64_t divide_balanced_upper(uint64_t *q, uint64_t *u, const uint64_t *v,
                                      size_t n, uint64_t *scratch)
{
    uint64_t high = compare(u + n, v, n) >= 0;
    if (high) (void)numz_words_sub_inplace(u + n, v, n);
    if (n <= NUMZ_DIVIDE_RECURSIVE_LEAF)
        numz_divide_normalised(q, u, 2 * n - 1, v, n);
    else {
        size_t upper = n / 3, low = n - upper;
        divide_block(q + low, u + low, v, n, upper, scratch);
        uint64_t carry = divide_block_upper(q, u, v, n, low, scratch, divide_balanced_upper);
        high += quotient_carry(q, low, n, carry);
    }
    return high;
}

/* Choose a larger exact upper quotient so only the retained remainder prefix needs its cross
 * product. With n=k+l and k>=2*l, dropping the low k-l words of the upper quotient changes
 * that product's retained high l words by less than one. Ignoring the low product half adds
 * less than one more such unit. Since the normalised low divisor is at least B^l/2, the
 * resulting complete quotient remains an upper estimate within four units, plus its child's
 * surplus. Add-backs correct any negative retained remainder before that child is entered.
 * Each level removes at least five digits, so the controlled two-units-per-digit bound still
 * covers every level. Roots retain the separate tighter kernel rather than this wider surplus. */
static uint64_t divide_prefix_upper(uint64_t *q, uint64_t *u, const uint64_t *v,
                                      size_t n, uint64_t *scratch)
{
    if (n <= NUMZ_DIVIDE_RECURSIVE_LEAF) {
        uint64_t high = compare(u + n, v, n) >= 0;
        if (high) (void)numz_words_sub_inplace(u + n, v, n);
        numz_divide_normalised(q, u, 2 * n - 1, v, n);
        return high;
    }
    size_t low = n / 3, upper = n - low;
    uint64_t *product = scratch, *child = product + 2 * low;
    uint64_t high = divide_balanced(q + low, u + 2 * low, v + low, upper, child);
    size_t a = normalised_count(q + upper, low), b = normalised_count(v, low);
    size_t used = numz_multiply_words(product, q + upper, a, v, b, child);
    memset(product + used, 0, (2 * low - used) * sizeof *product);
    uint64_t deficit = numz_words_sub_inplace(u + n, product + low, low);
    if (high) deficit += numz_words_sub_inplace(u + n, v, low);
    while (deficit) {
        size_t i = low;
        while (i < n && !q[i]) q[i++] = UINT64_MAX;
        if (i < n) --q[i];
        else --high;
        deficit -= numz_words_add(u + low, u + low, v, n);
    }
    uint64_t carry = divide_prefix_upper(q, u + upper, v + upper, low, child);
    high += quotient_carry(q, low, n, carry);
    return high;
}

/* Both error budgets share exact higher blocks and the same complete quotient publication. */
static size_t bounded_prepared(uint64_t *quotient, uint64_t *u, size_t count, const uint64_t *v,
                               size_t n, uint64_t *scratch, bounded_prefix_t evaluate)
{
    size_t digits = count - n + 1;
    memset(quotient, 0, (digits + 1) * sizeof(*quotient));
    size_t remaining = digits, k = (digits - 1) % n + 1;
    while (remaining) {
        remaining -= k;
        if (remaining)
            divide_block(quotient + remaining, u + remaining, v, n, k, scratch);
        else {
            uint64_t carry = divide_block_upper(quotient, u, v, n, k, scratch, evaluate);
            (void)quotient_carry(quotient, k, digits + 1, carry);
        }
        k = n;
    }
    return normalised_count(quotient, digits + 1);
}

/* Dense numerators favour the tighter reconstruction. Reciprocal numerators are powers of two;
 * they benefit from the shorter retained cross products. A non-zero preceding word rejects
 * ordinary dense spans immediately; the remaining bounded zero test admits this sparse family. */
static bounded_prefix_t bounded_prefix_kernel(const uint64_t *u, size_t count)
{
    uint64_t top = u[count - 1];
    if ((top & (top - 1)) || (count > 1 && u[count - 2])) return divide_balanced_upper;
    uint64_t lower = 0;
    for (size_t i = 0; i + 1 < count; ++i) lower |= u[i];
    static const bounded_prefix_t methods[] = {divide_balanced_upper, divide_prefix_upper};
    return methods[lower == 0];
}

/* Finite quotients select one complete kernel before consuming their scratch numerator. */
size_t numz_divide_bounded_recursive(uint64_t *quotient, uint64_t *u, size_t count,
                                     const uint64_t *v, size_t n)
{
    size_t workspace = numz_divide_recursive_storage_words(count);
    uint64_t scratch[workspace];
    return bounded_prepared(quotient, u, count, v, n, scratch, bounded_prefix_kernel(u, count));
}

/* Root consumers retain both their existing scratch frame and their tighter quotient surplus. */
size_t numz_divide_bounded_prepared(uint64_t *quotient, uint64_t *u, size_t count,
                                    const uint64_t *v, size_t n, uint64_t *scratch)
{
    return bounded_prepared(quotient, u, count, v, n, scratch, divide_balanced_upper);
}

/* Wide finite consumers retain the same upper-quotient proof without a size-limited automatic frame. */
size_t num_integer_divide_bounded_wide_words(uint64_t *quotient, uint64_t *u, size_t count,
                                             const uint64_t *v, size_t n)
{
    if (!quotient || !u || !v || n < 48 || count < n || count - n < 24) {
        errno = EINVAL;
        return SIZE_MAX;
    }
    size_t words = numz_divide_blocks_storage_words(count);
    if (words == SIZE_MAX || words > SIZE_MAX / sizeof(uint64_t)) {
        errno = EOVERFLOW;
        return SIZE_MAX;
    }
    uint64_t *scratch = malloc(words * sizeof(*scratch));
    if (!scratch) {
        errno = ENOMEM;
        return SIZE_MAX;
    }
    size_t used = bounded_prepared(quotient, u, count, v, n, scratch, bounded_prefix_kernel(u, count));
    free(scratch);
    return used;
}

/* Prepared consumers share the exact quotient-block loop without constructing or copying operands. */
void numz_divide_prepared_blocks(uint64_t *quotient, uint64_t *u, size_t count,
                                  const uint64_t *v, size_t divisor_count, uint64_t *scratch)
{
    size_t digits = count - divisor_count + 1;
    size_t remaining = digits, k = (digits - 1) % divisor_count + 1;
    while (remaining) {
        remaining -= k;
        divide_block(quotient + remaining, u + remaining, v, divisor_count, k, scratch);
        k = divisor_count;
    }
}

/* Copy and normalise once, then consume quotient blocks from most to least significant. */
size_t numz_divide_recursive(uint64_t *quotient, uint64_t *remainder,
                              const uint64_t *dividend, size_t dividend_count,
                              const uint64_t *divisor, size_t divisor_count,
                              uint64_t *workspace, size_t *remainder_count)
{
    size_t nq = dividend_count - divisor_count + 1;
    uint64_t *u = workspace, *v = u + dividend_count + 1, *scratch = v + divisor_count;
    unsigned shift = (unsigned)__builtin_clzll(divisor[divisor_count - 1]);
    if (shift) {
        u[dividend_count] = numz_shift_left_words(u, dividend, dividend_count, shift);
        numz_shift_left_words(v, divisor, divisor_count, shift);
    } else {
        memcpy(u, dividend, dividend_count * sizeof(*u));
        memcpy(v, divisor, divisor_count * sizeof(*v));
        u[dividend_count] = 0;
    }
    /* The carry word is below the divisor's high word, so the first prefix
     * already satisfies the quotient-block precondition. */
    numz_divide_prepared_blocks(quotient, u, dividend_count, v, divisor_count, scratch);
    if (shift)
        numz_shift_right_words_discard(remainder, u, divisor_count, shift);
    else
        memcpy(remainder, u, divisor_count * sizeof(*remainder));
    *remainder_count = normalised_count(remainder, divisor_count);
    return normalised_count(quotient, nq);
}

/* Owners share algorithm selection with its matching scratch bound. */
numz_divide_plan_t numz_divide_plan(size_t dividend_count, size_t divisor_count)
{
    static const numz_divide_plan_t algorithms[] = {
        [0] = {0, numz_divide_magnitudes},
        [1] = {0, numz_divide_recursive}
    };
    bool recursive = numz_divide_recursive_selected(dividend_count, divisor_count);
    numz_divide_plan_t plan = algorithms[recursive];
    size_t limit = SIZE_MAX / sizeof(uint64_t);
    plan.workspace_words = recursive ? numz_divide_recursive_storage_words(dividend_count) :
        divisor_count > limit - 2 || dividend_count > limit - divisor_count - 2 ? SIZE_MAX :
        dividend_count + divisor_count + 2;
    return plan;
}

/*
 * Checked exact division using low-word cancellation and one final quotient owner.
 *
 * Common binary factors are stripped without allocating intermediate numbers.
 * An odd divisor's modular inverse determines each quotient word directly.
 * Full-span subtraction verifies exactness before any result is published, so
 * malformed exact-division requests retain the public domain-error behaviour.
 * Validated heap operands can enter the same native owner kernel directly;
 * portable calls retain the common borrowed-view and temporary-scope policy.
 */
/* Compute only the quotient's low triangular system, then verify one complete product. */
static size_t bounded_quotient(uint64_t *q, uint64_t *a, size_t na, const uint64_t *b, size_t nb,
                               uint64_t inverse, const uint64_t *original, size_t original_count, unsigned shift)
{
    size_t count = na - nb + 1;
    if (a[na - 1] < b[nb - 1])
        --count;
    if (!count || count > nb)
        return numz_divide_cancel(q, a, na, b, nb, inverse);
    numz_divide_low_odd(q, a, count, b, inverse);
    while (count && !q[count - 1])
        --count;
    if (!count)
        return 0;
    uint64_t high = nb >= count ? numz_words_mul(a, b, nb, q, count) : numz_words_mul(a, q, count, b, nb);
    size_t product_count = nb + count - (high == 0);
    if (product_count != na)
        return 0;
    if (!shift)
        return !memcmp(a, original, na * sizeof(*a)) ? count : 0;
    for (size_t i = 0; i < na; ++i) {
        uint64_t word = original[i] >> shift;
        if (i + 1 < original_count)
            word |= original[i + 1] << (64 - shift);
        if (word != a[i])
            return 0;
    }
    return count;
}

/* Fill borrowed quotient storage while the owner retains its publication and allocation policy. */
size_t numz_divexact_words(uint64_t *q, const number_integer_view_t *left, const number_integer_view_t *right)
{
    size_t whole = 0;
    while (!right->words[whole]) {
        if (left->words[whole])
            goto inexact;
        ++whole;
    }
    unsigned shift = (unsigned)__builtin_ctzll(right->words[whole]);
    if (shift && (left->words[whole] & ((UINT64_C(1) << shift) - 1)))
        goto inexact;
    size_t na = left->count - whole, nb = right->count - whole, limit = SIZE_MAX / sizeof(uint64_t);
    if (na > (limit - 1) / 2) {
        errno = EOVERFLOW;
        return 0;
    }
    size_t capacity = 2 * na + 1;
    uint64_t small[256], *storage = capacity <= 256 ? small : malloc(capacity * sizeof(*storage));
    if (!storage)
        return 0;
    uint64_t *a = storage, *shifted_b = a + na + 1;
    const uint64_t *b = right->words + whole;
    if (shift) {
        numz_shift_right_words_discard(a, left->words + whole, na, shift);
        numz_shift_right_words_discard(shifted_b, b, nb, shift);
        b = shifted_b;
        na -= a[na - 1] == 0;
        nb -= b[nb - 1] == 0;
    } else {
        memcpy(a, left->words + whole, na * sizeof(*a));
    }
    a[na] = 0;
    size_t count = na >= nb ? na - nb + 1 : 0;
    if (count && a[na - 1] < b[nb - 1])
        --count;
    bool exact;
    if (nb == 1) {
        numz_word_division_t division = numz_words_div_word(q, a, na, b[0]);
        exact = division.remainder == 0;
        count = division.quotient_count;
    } else {
        uint64_t inverse = numz_odd_inverse_bytes[(b[0] & 255) / 2];
        for (unsigned i = 0; i < 3; ++i)
            inverse *= 2 - b[0] * inverse;
        if (na >= nb && na - nb < 8 && nb >= 5 && nb <= 7)
            count = bounded_quotient(q, a, na, b, nb, inverse, left->words + whole, left->count - whole, shift);
        else
            count = na >= nb ? numz_divide_cancel(q, a, na, b, nb, inverse) : 0;
        exact = count != 0;
    }
    if (storage != small)
        free(storage);
    if (!exact)
        errno = EDOM;
    return exact ? count : 0;
inexact:
    errno = EDOM;
    return 0;
}

/* A quotient of at least three words can be filled directly in its only persistent owner. */
number_t numz_divexact_wide_views(const number_integer_view_t *left, const number_integer_view_t *right)
{
    if (left->count - right->count >= 3)
        return numz_divexact_span_owned(left, right);
    uint64_t quotient[4];
    size_t count = numz_divexact_words(quotient, left, right);
    return count ? num_integer_from_words(quotient, count, left->negative != right->negative) : (number_t){0};
}

#if !defined(MARS_NUMZ_EXACT_VALUE_NATIVE)
/* Preserve the complete checked division policy for portable validated heap calls. */
number_t numz_divexact_heap_owned(number_t dividend, number_t divisor)
{
    return numz_divexact_checked_owned(dividend, divisor);
}
#endif

/* Validate once, handle native quotients without wide scratch, and retain checked multiword division. */
number_t numz_divexact_checked_owned(number_t dividend, number_t divisor)
{
    number_integer_view_t left, right;
    if (!num_integer_borrow_pair(&dividend, &divisor, &left, &right)) {
        errno = EINVAL;
        return (number_t){0};
    }
    if (!right.count || left.count < right.count) {
        if (right.count && !left.count)
            return num_create_from_long(0);
        errno = EDOM;
        return (number_t){0};
    }
    if (left.count <= 2) {
        uint64_t high = left.count == 2 ? left.words[1] : 0;
        unsigned __int128 quotient;
        if (right.count == 1 && high < right.words[0]) {
            numz_digit_division_t digit = numz_divide_digit(high, left.words[0], right.words[0]);
            if (digit.remainder)
                goto inexact;
            quotient = digit.quotient;
        } else {
            unsigned __int128 a = (unsigned __int128)high << 64 | left.words[0];
            unsigned __int128 b = (unsigned __int128)(right.count == 2 ? right.words[1] : 0) << 64 |
                                  right.words[0];
            quotient = a / b;
            if (a % b)
                goto inexact;
        }
        return num_integer_from_u128(quotient, left.negative != right.negative);
    }
    return numz_divexact_wide_views(&left, &right);
inexact:
    errno = EDOM;
    return (number_t){0};
}
