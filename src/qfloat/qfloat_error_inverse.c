/**
 * @file qfloat_error_inverse.c
 * @brief Native inverse error functions with central polynomial evaluation and stable tail refinement.
 *
 * Packed Taylor rows use coefficients generated at 512-bit precision and positive-coefficient remainder bounds.
 * Evaluation uses native double-double arithmetic. Outside the central range, a machine-double starting guess
 * is polished before double-double Halley refinement against the original probability. Rounding-cycle detection
 * retains the best native residual without changing the stopping tolerance. No mutable state or allocation is used;
 * the public qfloat API documents native precision, exponent range and leading-endpoint restrictions.
 */
#include <math.h>

#include "qfloat-t.h"

enum { QF_ERFINV_HALLEY_MAX_STEPS = 40 };

/* Positive Taylor coefficients follow y''=2*y*(y')^2, generated at 512 bits.
 * Centres 0,1/8,...,1/2 cover [0,9/16); origin storage omits even coefficients.
 * With R=(1-centre)/2 and |delta|<=1/16, positivity bounds each omitted tail by
 * erfinv(centre+R)*(|delta|/R)^(degree+1). The selected degrees keep this below 1e-39.
 * Packed non-origin rows contain no unused slots. */
static const qfloat_t inverse_error_origin[22] = {
    [  0] = {    0x1.c5bf891b4ef6bp-1,   -0x1.618f13eb7ca89p-55}, /* inverse centre 0/8, degree 1 */
    [  1] = {    0x1.db29fb2fee5e4p-3,   -0x1.3ea2ef8dde075p-60}, /* inverse centre 0/8, degree 3 */
    [  2] = {    0x1.053c2c0ab91c5p-3,     0x1.cec68daff0d8p-61}, /* inverse centre 0/8, degree 5 */
    [  3] = {    0x1.62847c47dda48p-4,   -0x1.0e9d101c608a2p-58}, /* inverse centre 0/8, degree 7 */
    [  4] = {    0x1.0a13189c6ef7ap-4,   -0x1.23650dd1d38d3p-58}, /* inverse centre 0/8, degree 9 */
    [  5] = {    0x1.a7c85c89bb08bp-5,    0x1.7891291139022p-59}, /* inverse centre 0/8, degree 11 */
    [  6] = {    0x1.5eeb1d488e312p-5,    0x1.a340a045a76acp-59}, /* inverse centre 0/8, degree 13 */
    [  7] = {    0x1.2aba98b98c6bcp-5,    0x1.95302078d6ea7p-60}, /* inverse centre 0/8, degree 15 */
    [  8] = {    0x1.0398a906bd082p-5,    0x1.19a2949561881p-60}, /* inverse centre 0/8, degree 17 */
    [  9] = {    0x1.ca6f47e062dc7p-6,    0x1.6a59ca75ae1bbp-62}, /* inverse centre 0/8, degree 19 */
    [ 10] = {    0x1.99f7081a343aap-6,   -0x1.5aca95c367c6bp-60}, /* inverse centre 0/8, degree 21 */
    [ 11] = {    0x1.7270a3e16373ep-6,   -0x1.ae1c44a3d5827p-60}, /* inverse centre 0/8, degree 23 */
    [ 12] = {    0x1.519f19f3734f1p-6,    0x1.72edade085789p-61}, /* inverse centre 0/8, degree 25 */
    [ 13] = {    0x1.35f4c1190186fp-6,    0x1.fa92ad376ad72p-61}, /* inverse centre 0/8, degree 27 */
    [ 14] = {    0x1.1e5536014bb5dp-6,    -0x1.9a343b84ed8ap-60}, /* inverse centre 0/8, degree 29 */
    [ 15] = {    0x1.09efd97a0dec9p-6,   -0x1.54ac1c62c95fap-60}, /* inverse centre 0/8, degree 31 */
    [ 16] = {    0x1.f0507fecfff79p-7,    0x1.1e2d0b25476eep-61}, /* inverse centre 0/8, degree 33 */
    [ 17] = {    0x1.d10dc68aea61ap-7,   -0x1.3aae82914c015p-62}, /* inverse centre 0/8, degree 35 */
    [ 18] = {    0x1.b55dce5b9ce6dp-7,    0x1.bb606b693e0e5p-62}, /* inverse centre 0/8, degree 37 */
    [ 19] = {    0x1.9cae2b86260a9p-7,    0x1.bca0f014900c3p-63}, /* inverse centre 0/8, degree 39 */
    [ 20] = {    0x1.8689e9a2ab53ep-7,    0x1.960d2a3e52d9ep-61}, /* inverse centre 0/8, degree 41 */
    [ 21] = {    0x1.72928460d1068p-7,    0x1.6d407a78e34e1p-61}, /* inverse centre 0/8, degree 43 */
};

static const unsigned short inverse_error_offsets[5] = {0,49,102,161,230};
static const qfloat_t inverse_error_coefficients[230] = {
    [  0] = {     0x1.c79ed33d00abp-4,   -0x1.5e6a32d95bec2p-59}, /* inverse centre 1/8, degree 0 */
    [  1] = {    0x1.cb65be7d3fc3bp-1,   -0x1.41b26ae5aa0d2p-57}, /* inverse centre 1/8, degree 1 */
    [  2] = {    0x1.6ecf30fa35daep-4,    0x1.45af6e7785ae9p-59}, /* inverse centre 1/8, degree 2 */
    [  3] = {    0x1.02c5294dcbd01p-2,    0x1.1496c38df3f85p-60}, /* inverse centre 1/8, degree 3 */
    [  4] = {    0x1.5fd5f8532cf16p-4,   -0x1.b69a1d5b2e69ap-61}, /* inverse centre 1/8, degree 4 */
    [  5] = {    0x1.43af2779bd1d7p-3,   -0x1.60e7ea9f76ad8p-60}, /* inverse centre 1/8, degree 5 */
    [  6] = {    0x1.64fe1508c54ccp-4,   -0x1.f0d17310eed4fp-58}, /* inverse centre 1/8, degree 6 */
    [  7] = {    0x1.053b6752c88ecp-3,    0x1.5273d4de76cb9p-58}, /* inverse centre 1/8, degree 7 */
    [  8] = {    0x1.76fe523cc1eecp-4,    0x1.929c474e16308p-58}, /* inverse centre 1/8, degree 8 */
    [  9] = {    0x1.e1d8dbd3c727fp-4,   -0x1.e9ea790bb3ff3p-59}, /* inverse centre 1/8, degree 9 */
    [ 10] = {    0x1.94561c8eacd74p-4,   -0x1.8dcd822778cd4p-59}, /* inverse centre 1/8, degree 10 */
    [ 11] = {    0x1.e230202a6b059p-4,    0x1.50660bf4e9224p-58}, /* inverse centre 1/8, degree 11 */
    [ 12] = {    0x1.bd5cb8c87faf1p-4,   -0x1.25bb3474fb5f3p-59}, /* inverse centre 1/8, degree 12 */
    [ 13] = {    0x1.fd2402ebb80e9p-4,   -0x1.9c82844c1ac8dp-61}, /* inverse centre 1/8, degree 13 */
    [ 14] = {    0x1.f368e9eef8643p-4,    0x1.900b5a2b9eda4p-58}, /* inverse centre 1/8, degree 14 */
    [ 15] = {    0x1.16eb5938262cbp-3,    0x1.9bf27641f0ea2p-58}, /* inverse centre 1/8, degree 15 */
    [ 16] = {    0x1.1c4e5bbb8313bp-3,   -0x1.b5fda4bf4a532p-57}, /* inverse centre 1/8, degree 16 */
    [ 17] = {    0x1.39c614f9e2c25p-3,    0x1.1e007ee3aee5fp-59}, /* inverse centre 1/8, degree 17 */
    [ 18] = {    0x1.47f348577dedfp-3,    0x1.58fabb37e1825p-58}, /* inverse centre 1/8, degree 18 */
    [ 19] = {    0x1.67f090aa63bf7p-3,   -0x1.72e56ff3e1d14p-57}, /* inverse centre 1/8, degree 19 */
    [ 20] = {    0x1.7e8e2184e1c3cp-3,    0x1.24e76d03b0b26p-63}, /* inverse centre 1/8, degree 20 */
    [ 21] = {    0x1.a316e25aa4307p-3,   -0x1.a97f26fb8b438p-57}, /* inverse centre 1/8, degree 21 */
    [ 22] = {    0x1.c29433ac07cccp-3,    0x1.7efc404bd20b5p-60}, /* inverse centre 1/8, degree 22 */
    [ 23] = {    0x1.edb17387124e8p-3,   -0x1.f4d1c560279d4p-57}, /* inverse centre 1/8, degree 23 */
    [ 24] = {    0x1.0b92602462df1p-2,   -0x1.2e989ec03b551p-57}, /* inverse centre 1/8, degree 24 */
    [ 25] = {    0x1.25899006785edp-2,    0x1.27553fa3c61dep-57}, /* inverse centre 1/8, degree 25 */
    [ 26] = {    0x1.40193dfc464d9p-2,    0x1.2bf13c01ec495p-56}, /* inverse centre 1/8, degree 26 */
    [ 27] = {    0x1.5fc645a0ecb48p-2,   -0x1.1b313677841a2p-57}, /* inverse centre 1/8, degree 27 */
    [ 28] = {    0x1.815c82567efbap-2,   -0x1.51db25f9bf4c8p-62}, /* inverse centre 1/8, degree 28 */
    [ 29] = {    0x1.a850fa1f5f80dp-2,   -0x1.0238b1949adc3p-57}, /* inverse centre 1/8, degree 29 */
    [ 30] = {    0x1.d2809a8e4c3a5p-2,    0x1.77e3e2c23afc2p-57}, /* inverse centre 1/8, degree 30 */
    [ 31] = {    0x1.01551cbbdf37fp-1,   -0x1.736d4abd3ef82p-55}, /* inverse centre 1/8, degree 31 */
    [ 32] = {    0x1.1bbe0b0119a99p-1,   -0x1.2f4ca8e2ffba2p-55}, /* inverse centre 1/8, degree 32 */
    [ 33] = {    0x1.39a07160e88b7p-1,   -0x1.727780c09aad7p-55}, /* inverse centre 1/8, degree 33 */
    [ 34] = {    0x1.5aa7800cdee1ap-1,   -0x1.c94c9ac01e62cp-55}, /* inverse centre 1/8, degree 34 */
    [ 35] = {    0x1.7fd7eb2ec9419p-1,     0x1.5791a6ee07dap-56}, /* inverse centre 1/8, degree 35 */
    [ 36] = {    0x1.a924a11d91626p-1,    0x1.76c3643ceeab3p-55}, /* inverse centre 1/8, degree 36 */
    [ 37] = {    0x1.d7866d98120ebp-1,   -0x1.a2e4174aa0901p-56}, /* inverse centre 1/8, degree 37 */
    [ 38] = {    0x1.059909142d0d3p+0,   -0x1.a4a4ee9c254a2p-55}, /* inverse centre 1/8, degree 38 */
    [ 39] = {    0x1.2293501b6c58cp+0,   -0x1.3101afc8c80efp-54}, /* inverse centre 1/8, degree 39 */
    [ 40] = {    0x1.42ed098787e88p+0,   -0x1.d34d62bb481efp-54}, /* inverse centre 1/8, degree 40 */
    [ 41] = {    0x1.6731855f13293p+0,   -0x1.4f33c3b3f5396p-54}, /* inverse centre 1/8, degree 41 */
    [ 42] = {    0x1.8fbe77fba07a5p+0,   -0x1.0fa44b9acfa2ep-54}, /* inverse centre 1/8, degree 42 */
    [ 43] = {    0x1.bd33df1a71cb3p+0,    0x1.db04eee8e8f35p-55}, /* inverse centre 1/8, degree 43 */
    [ 44] = {    0x1.f0169d4484bd6p+0,   -0x1.00aa68dc65688p-54}, /* inverse centre 1/8, degree 44 */
    [ 45] = {    0x1.14929728ab2c8p+1,    0x1.ececeef092a8cp-55}, /* inverse centre 1/8, degree 45 */
    [ 46] = {     0x1.348950722368p+1,    0x1.86be081063b36p-54}, /* inverse centre 1/8, degree 46 */
    [ 47] = {    0x1.5863aa77f2265p+1,    0x1.463d8e5f34e72p-54}, /* inverse centre 1/8, degree 47 */
    [ 48] = {    0x1.80973100c5457p+1,    -0x1.8589362493c1p-53}, /* inverse centre 1/8, degree 48 */
    [ 49] = {     0x1.cd70681d5ff7p-3,    0x1.07285720620f7p-59}, /* inverse centre 2/8, degree 0 */
    [ 50] = {    0x1.dd60ae12450d6p-1,   -0x1.95e9b797ab366p-55}, /* inverse centre 2/8, degree 1 */
    [ 51] = {    0x1.91247853c12f9p-3,    0x1.057380a399037p-61}, /* inverse centre 2/8, degree 2 */
    [ 52] = {    0x1.4cd8887b9fafcp-2,    0x1.d8b2c047d1948p-60}, /* inverse centre 2/8, degree 3 */
    [ 53] = {    0x1.ba40863fc84d2p-3,   -0x1.f85335a443b6ep-58}, /* inverse centre 2/8, degree 4 */
    [ 54] = {    0x1.1ea3d07253a3fp-2,    0x1.a1144a7482ea7p-56}, /* inverse centre 2/8, degree 5 */
    [ 55] = {    0x1.0fb9131913e5cp-2,    0x1.8401b7b1788f6p-56}, /* inverse centre 2/8, degree 6 */
    [ 56] = {    0x1.49535aabb31e5p-2,    0x1.998e82bfc3897p-56}, /* inverse centre 2/8, degree 7 */
    [ 57] = {    0x1.67a65c895b753p-2,   -0x1.4c298837b3ffcp-56}, /* inverse centre 2/8, degree 8 */
    [ 58] = {    0x1.afd88581051bap-2,   -0x1.c3abc18270ad6p-56}, /* inverse centre 2/8, degree 9 */
    [ 59] = {    0x1.f6715ce37bb5bp-2,    0x1.0a662dc89b5a4p-56}, /* inverse centre 2/8, degree 10 */
    [ 60] = {    0x1.2ff4c2f0316a1p-1,    0x1.7ddfb6ead0644p-56}, /* inverse centre 2/8, degree 11 */
    [ 61] = {    0x1.6d395b79c2b57p-1,    0x1.a108e27c32b1bp-56}, /* inverse centre 2/8, degree 12 */
    [ 62] = {    0x1.bec4e2500a95ap-1,    0x1.abda49668611cp-55}, /* inverse centre 2/8, degree 13 */
    [ 63] = {    0x1.1180797a60163p+0,    0x1.3dacef0534441p-54}, /* inverse centre 2/8, degree 14 */
    [ 64] = {    0x1.520768fa82566p+0,    -0x1.3953cd3637e7p-56}, /* inverse centre 2/8, degree 15 */
    [ 65] = {    0x1.a30473d6b6462p+0,   -0x1.54fbf5250c9a6p-55}, /* inverse centre 2/8, degree 16 */
    [ 66] = {    0x1.05332ee1c8b25p+1,   -0x1.069c9cb122e8bp-53}, /* inverse centre 2/8, degree 17 */
    [ 67] = {     0x1.46ae7a0944cbp+1,   -0x1.0a23c007f51a6p-54}, /* inverse centre 2/8, degree 18 */
    [ 68] = {    0x1.9a3482a04af44p+1,   -0x1.89e80f96219a9p-54}, /* inverse centre 2/8, degree 19 */
    [ 69] = {    0x1.02484603041c8p+2,   -0x1.be43177fb49fcp-52}, /* inverse centre 2/8, degree 20 */
    [ 70] = {    0x1.463a737661ab8p+2,   -0x1.de80e56eee2c7p-52}, /* inverse centre 2/8, degree 21 */
    [ 71] = {    0x1.9d1150fbab2acp+2,   -0x1.866865704d6fdp-52}, /* inverse centre 2/8, degree 22 */
    [ 72] = {    0x1.062394a54f696p+3,   -0x1.339fd47ac9cfap-51}, /* inverse centre 2/8, degree 23 */
    [ 73] = {    0x1.4d6a0edfdc3f1p+3,   -0x1.7b26f46d830cep-52}, /* inverse centre 2/8, degree 24 */
    [ 74] = {    0x1.a8e8fc9b2c6b7p+3,   -0x1.e830277010bb2p-52}, /* inverse centre 2/8, degree 25 */
    [ 75] = {    0x1.0f3e159a2b43ap+4,    0x1.49d2a262b4b98p-51}, /* inverse centre 2/8, degree 26 */
    [ 76] = {    0x1.5ae07d93ec888p+4,   -0x1.ec180ad6cccd9p-53}, /* inverse centre 2/8, degree 27 */
    [ 77] = {    0x1.bc48e3961fa5ap+4,   -0x1.29de7ca18bd7cp-52}, /* inverse centre 2/8, degree 28 */
    [ 78] = {    0x1.1cee9c11a1d3ep+5,    0x1.82f90289b6cedp-51}, /* inverse centre 2/8, degree 29 */
    [ 79] = {    0x1.6df51d25762a1p+5,    0x1.57930387fa224p-49}, /* inverse centre 2/8, degree 30 */
    [ 80] = {    0x1.d69c61bdf44a9p+5,    0x1.6016d9b7f1d88p-50}, /* inverse centre 2/8, degree 31 */
    [ 81] = {    0x1.2ef30106addfap+6,   -0x1.e253a673c25bap-48}, /* inverse centre 2/8, degree 32 */
    [ 82] = {    0x1.86774bec1d7b9p+6,   -0x1.5dc9c77a18d07p-48}, /* inverse centre 2/8, degree 33 */
    [ 83] = {    0x1.f7c8558b35488p+6,    0x1.4205ba8ad4f4fp-48}, /* inverse centre 2/8, degree 34 */
    [ 84] = {    0x1.454e9e2f88778p+7,   -0x1.cdd2864b34508p-48}, /* inverse centre 2/8, degree 35 */
    [ 85] = {    0x1.a4811a3bd4af1p+7,   -0x1.76e3188580667p-47}, /* inverse centre 2/8, degree 36 */
    [ 86] = {    0x1.1003b1d8f88b3p+8,    -0x1.e48f344ecaa3p-48}, /* inverse centre 2/8, degree 37 */
    [ 87] = {    0x1.6034f53bc43fbp+8,    0x1.9310fd7b7b9efp-46}, /* inverse centre 2/8, degree 38 */
    [ 88] = {    0x1.c864bf2835ccdp+8,   -0x1.0b334deab820bp-48}, /* inverse centre 2/8, degree 39 */
    [ 89] = {     0x1.27eaba7f147fp+9,    0x1.5c28290c5a022p-46}, /* inverse centre 2/8, degree 40 */
    [ 90] = {    0x1.80005b2e5055cp+9,    0x1.0d01d81423331p-45}, /* inverse centre 2/8, degree 41 */
    [ 91] = {    0x1.f2a2de5a9b576p+9,    -0x1.615945f5d5f2p-46}, /* inverse centre 2/8, degree 42 */
    [ 92] = {   0x1.43f36b7a82dc5p+10,   -0x1.91085038d477fp-46}, /* inverse centre 2/8, degree 43 */
    [ 93] = {   0x1.a52da8035779cp+10,    0x1.311e4e44a8f46p-44}, /* inverse centre 2/8, degree 44 */
    [ 94] = {   0x1.11f36a8e01865p+11,   -0x1.fb63255839e65p-43}, /* inverse centre 2/8, degree 45 */
    [ 95] = {   0x1.649290fcc42f2p+11,    -0x1.5e01d4c8d1c7p-46}, /* inverse centre 2/8, degree 46 */
    [ 96] = {   0x1.d05b38cc6b36fp+11,    0x1.ad2eabdbf7b7fp-44}, /* inverse centre 2/8, degree 47 */
    [ 97] = {   0x1.2e8338a283c9ep+12,    0x1.1ed60351b450cp-44}, /* inverse centre 2/8, degree 48 */
    [ 98] = {   0x1.8a5800dc5bc6fp+12,   -0x1.ba5ebf6c170fbp-42}, /* inverse centre 2/8, degree 49 */
    [ 99] = {   0x1.012505c02bafbp+13,   -0x1.7c3ca71ad24bdp-41}, /* inverse centre 2/8, degree 50 */
    [100] = {   0x1.4f8208197bd77p+13,    0x1.a3b715c0bdc2ep-43}, /* inverse centre 2/8, degree 51 */
    [101] = {   0x1.b5f059aac4b3bp+13,    0x1.6f7580b419299p-42}, /* inverse centre 2/8, degree 52 */
    [102] = {    0x1.61e973f3ba1cdp-2,   -0x1.df5febdd7bda9p-57}, /* inverse centre 3/8, degree 0 */
    [103] = {    0x1.ff51a72a1b6b7p-1,    0x1.78faec861b2e2p-55}, /* inverse centre 3/8, degree 1 */
    [104] = {    0x1.60f89580a60a3p-2,    0x1.7a92fde63e76bp-57}, /* inverse centre 3/8, degree 2 */
    [105] = {    0x1.f669ef0c6b3b2p-2,    0x1.23e3f997abea4p-57}, /* inverse centre 3/8, degree 3 */
    [106] = {    0x1.eece61ce0cb22p-2,   -0x1.a2ffaa91105c1p-57}, /* inverse centre 3/8, degree 4 */
    [107] = {    0x1.4835002be8281p-1,    0x1.8973ed6b81926p-55}, /* inverse centre 3/8, degree 5 */
    [108] = {    0x1.9cfd4b8f5de99p-1,    0x1.bbf72e0ded073p-63}, /* inverse centre 3/8, degree 6 */
    [109] = {    0x1.19287bcbcc0e4p+0,    0x1.8b0f277888c3dp-54}, /* inverse centre 3/8, degree 7 */
    [110] = {    0x1.8021a71cec83dp+0,     0x1.f1e862fa905dp-59}, /* inverse centre 3/8, degree 8 */
    [111] = {    0x1.0dca96754ba98p+1,   -0x1.365a44677d87fp-54}, /* inverse centre 3/8, degree 9 */
    [112] = {    0x1.7ed517f855c2dp+1,    0x1.3e27758bd6499p-54}, /* inverse centre 3/8, degree 10 */
    [113] = {    0x1.135207d739f89p+2,    0x1.11ad5e87cfed5p-53}, /* inverse centre 3/8, degree 11 */
    [114] = {    0x1.8f734392c429fp+2,    0x1.0c70ad1824676p-52}, /* inverse centre 3/8, degree 12 */
    [115] = {    0x1.2436b6cb767c3p+3,    0x1.06f72c9153623p-51}, /* inverse centre 3/8, degree 13 */
    [116] = {    0x1.ae5d98be0a9bep+3,   -0x1.b50ca05a99b9ep-51}, /* inverse centre 3/8, degree 14 */
    [117] = {    0x1.3ecc1ad3b9771p+4,    0x1.f6af57ba6c3c2p-52}, /* inverse centre 3/8, degree 15 */
    [118] = {    0x1.daaffcaf9cefcp+4,    0x1.d60b45a36cf9ep-50}, /* inverse centre 3/8, degree 16 */
    [119] = {    0x1.62fc1232edd7bp+5,    0x1.e4040202ad0fbp-50}, /* inverse centre 3/8, degree 17 */
    [120] = {    0x1.0a82de2a4bd6bp+6,   -0x1.309869b144271p-51}, /* inverse centre 3/8, degree 18 */
    [121] = {    0x1.9194b8eb9d7acp+6,    0x1.ba9e1f7430693p-48}, /* inverse centre 3/8, degree 19 */
    [122] = {    0x1.2f80a1938e22fp+7,   -0x1.38f0c3c96cef4p-47}, /* inverse centre 3/8, degree 20 */
    [123] = {    0x1.cc0dec447cdfcp+7,   -0x1.2996b5c434531p-49}, /* inverse centre 3/8, degree 21 */
    [124] = {    0x1.5d92ae3865a77p+8,    0x1.346f4ae12fc78p-49}, /* inverse centre 3/8, degree 22 */
    [125] = {    0x1.0a3e3b8c0181ap+9,   -0x1.581bdb03cb46fp-48}, /* inverse centre 3/8, degree 23 */
    [126] = {    0x1.966b20b88e72ap+9,    0x1.a63c38f657da3p-45}, /* inverse centre 3/8, degree 24 */
    [127] = {   0x1.36cdd9c218be1p+10,    0x1.7faf4484745bdp-46}, /* inverse centre 3/8, degree 25 */
    [128] = {   0x1.dc393fef0b79dp+10,    0x1.e7c03c1b962c4p-44}, /* inverse centre 3/8, degree 26 */
    [129] = {   0x1.6d72de2eb264dp+11,    0x1.ca685bec5449dp-43}, /* inverse centre 3/8, degree 27 */
    [130] = {   0x1.18df828fae888p+12,   -0x1.8fd87b4d82724p-43}, /* inverse centre 3/8, degree 28 */
    [131] = {   0x1.b05bef4e09a21p+12,   -0x1.24a5fec244d07p-43}, /* inverse centre 3/8, degree 29 */
    [132] = {   0x1.4d37989919d25p+13,    0x1.3e8a5d9b049cdp-41}, /* inverse centre 3/8, degree 30 */
    [133] = {   0x1.0120de93a2595p+14,    0x1.02b18e5c504fbp-40}, /* inverse centre 3/8, degree 31 */
    [134] = {   0x1.8d4a51ac04dc5p+14,   -0x1.018b8340b4235p-41}, /* inverse centre 3/8, degree 32 */
    [135] = {   0x1.33433c122200bp+15,    0x1.efbe65aabd931p-39}, /* inverse centre 3/8, degree 33 */
    [136] = {   0x1.dbc23da33a821p+15,   -0x1.d3c4afc493c29p-40}, /* inverse centre 3/8, degree 34 */
    [137] = {   0x1.70aed35a290bdp+16,   -0x1.4247f5b320e13p-39}, /* inverse centre 3/8, degree 35 */
    [138] = {   0x1.1df7528be350fp+17,   -0x1.15bfbe13e6bbfp-38}, /* inverse centre 3/8, degree 36 */
    [139] = {   0x1.bbff1aa2b616dp+17,    0x1.d113592fa3eccp-38}, /* inverse centre 3/8, degree 37 */
    [140] = {   0x1.58f595586930bp+18,    0x1.97f13ccfca12fp-36}, /* inverse centre 3/8, degree 38 */
    [141] = {   0x1.0c384b1278842p+19,    0x1.4e671b993ea4cp-36}, /* inverse centre 3/8, degree 39 */
    [142] = {    0x1.a168b2746718p+19,    0x1.e1b166c276514p-38}, /* inverse centre 3/8, degree 40 */
    [143] = {    0x1.4504089c672dp+20,   -0x1.205eb77c1a90cp-35}, /* inverse centre 3/8, degree 41 */
    [144] = {   0x1.fa7b726552af2p+20,   -0x1.c38dc5e8e859dp-34}, /* inverse centre 3/8, degree 42 */
    [145] = {   0x1.8ae1d463c4d11p+21,    0x1.b4ca1aa10e9bfp-33}, /* inverse centre 3/8, degree 43 */
    [146] = {   0x1.340eb081a78edp+22,   -0x1.630529d7e27bap-37}, /* inverse centre 3/8, degree 44 */
    [147] = {   0x1.e0ec0dc2a6b6ep+22,    0x1.59c60d45b673dp-33}, /* inverse centre 3/8, degree 45 */
    [148] = {   0x1.7799a435d94b7p+23,    0x1.74e5e1bf5be5cp-31}, /* inverse centre 3/8, degree 46 */
    [149] = {   0x1.257f5d71023fcp+24,    0x1.e70aac179b6fcp-30}, /* inverse centre 3/8, degree 47 */
    [150] = {   0x1.cae9e965848ddp+24,   -0x1.18bc4c4f18cb4p-32}, /* inverse centre 3/8, degree 48 */
    [151] = {   0x1.66f3be3a0798cp+25,    0x1.75b88a01f8591p-30}, /* inverse centre 3/8, degree 49 */
    [152] = {   0x1.18e4d946408e4p+26,   -0x1.ff382dbcb63eap-28}, /* inverse centre 3/8, degree 50 */
    [153] = {   0x1.b7d0c7157f5e9p+26,    0x1.1cab19329dfd5p-32}, /* inverse centre 3/8, degree 51 */
    [154] = {   0x1.5878c3812571bp+27,   -0x1.f160de39f13ffp-27}, /* inverse centre 3/8, degree 52 */
    [155] = {   0x1.0de838919180ap+28,    0x1.0911a38afd2b8p-26}, /* inverse centre 3/8, degree 53 */
    [156] = {    0x1.a721d8458d7ep+28,    0x1.1f59dc5662f7dp-26}, /* inverse centre 3/8, degree 54 */
    [157] = {   0x1.4bcc0bbeae2f2p+29,    0x1.6c599629cf551p-26}, /* inverse centre 3/8, degree 55 */
    [158] = {   0x1.0445aa7c6ed29p+30,    0x1.b61d173e8096ep-25}, /* inverse centre 3/8, degree 56 */
    [159] = {   0x1.9879b02171cdep+30,   -0x1.25ec7b5587adep-24}, /* inverse centre 3/8, degree 57 */
    [160] = {   0x1.40a4985ef7d6fp+31,    0x1.247448d8adc3ep-23}, /* inverse centre 3/8, degree 58 */
    [161] = {    0x1.e861fbb24c00ap-2,   -0x1.46566191af822p-58}, /* inverse centre 4/8, degree 0 */
    [162] = {     0x1.1cd25bd382b7p+0,   -0x1.d25f978f90b24p-56}, /* inverse centre 4/8, degree 1 */
    [163] = {    0x1.2e45648e17d05p-1,    0x1.27545bd07df87p-55}, /* inverse centre 4/8, degree 2 */
    [164] = {    0x1.c0e72dd9585e8p-1,      0x1.edd2ed7f19ep-56}, /* inverse centre 4/8, degree 3 */
    [165] = {    0x1.2f5f92cdee57cp+0,   -0x1.e0f552ec1f277p-56}, /* inverse centre 4/8, degree 4 */
    [166] = {    0x1.de86753a8b4c2p+0,    0x1.f1114115faa8ep-54}, /* inverse centre 4/8, degree 5 */
    [167] = {    0x1.8226e3a4c9d52p+1,   -0x1.0de1b828af156p-53}, /* inverse centre 4/8, degree 6 */
    [168] = {    0x1.44dc162f0236ap+2,    0x1.eaa0e9999accfp-53}, /* inverse centre 4/8, degree 7 */
    [169] = {    0x1.172ab19f14f1bp+3,    0x1.397883858405fp-52}, /* inverse centre 4/8, degree 8 */
    [170] = {    0x1.e91b3472c8251p+3,    0x1.53e98959211b7p-51}, /* inverse centre 4/8, degree 9 */
    [171] = {    0x1.b283d233a03e6p+4,    0x1.f0a1adb0d3425p-52}, /* inverse centre 4/8, degree 10 */
    [172] = {    0x1.868acf89885a6p+5,    0x1.63639f51b5262p-51}, /* inverse centre 4/8, degree 11 */
    [173] = {    0x1.625c0a95b83c7p+6,   -0x1.a4c3547ac13dfp-48}, /* inverse centre 4/8, degree 12 */
    [174] = {    0x1.4419ef4d9d804p+7,   -0x1.a7f5010197effp-48}, /* inverse centre 4/8, degree 13 */
    [175] = {    0x1.2a6f8a15be45dp+8,    0x1.9508148de0261p-46}, /* inverse centre 4/8, degree 14 */
    [176] = {    0x1.1467882398403p+9,    0x1.45104822ba405p-46}, /* inverse centre 4/8, degree 15 */
    [177] = {    0x1.014ba069c378p+10,    0x1.6c8e17866fbc2p-47}, /* inverse centre 4/8, degree 16 */
    [178] = {   0x1.e124201285fb4p+10,   -0x1.a3dc89a9fcfa7p-44}, /* inverse centre 4/8, degree 17 */
    [179] = {   0x1.c3a16754dc25fp+11,   -0x1.aaa20874bb96fp-43}, /* inverse centre 4/8, degree 18 */
    [180] = {   0x1.a9690d16d0727p+12,   -0x1.877892e58b4f5p-45}, /* inverse centre 4/8, degree 19 */
    [181] = {   0x1.91f7594e08a69p+13,   -0x1.4155532c8bf29p-41}, /* inverse centre 4/8, degree 20 */
    [182] = {   0x1.7ce281fd2e964p+14,   -0x1.7cbd0547cd449p-43}, /* inverse centre 4/8, degree 21 */
    [183] = {   0x1.69d49be4e1e46p+15,    0x1.15203ebe5d53dp-39}, /* inverse centre 4/8, degree 22 */
    [184] = {   0x1.58872aa0df4dbp+16,    0x1.6f91b32fd38f2p-40}, /* inverse centre 4/8, degree 23 */
    [185] = {   0x1.48bfd310bce9ap+17,    0x1.df384066a1077p-39}, /* inverse centre 4/8, degree 24 */
    [186] = {   0x1.3a4ddd8bb9653p+18,    0x1.fcdb4e50bd84ep-36}, /* inverse centre 4/8, degree 25 */
    [187] = {   0x1.2d084ea32933ep+19,    0x1.3dde7a298e123p-36}, /* inverse centre 4/8, degree 26 */
    [188] = {   0x1.20cc6eabc8d7ep+20,    0x1.6ce6047281bf8p-34}, /* inverse centre 4/8, degree 27 */
    [189] = {   0x1.157ca3c953267p+21,     0x1.b7132b54ec6bp-35}, /* inverse centre 4/8, degree 28 */
    [190] = {   0x1.0aff8a2ce8f99p+22,    0x1.fb22d3cc6cf2bp-34}, /* inverse centre 4/8, degree 29 */
    [191] = {    0x1.013f3bb89989p+23,    0x1.4961017805f7bp-34}, /* inverse centre 4/8, degree 30 */
    [192] = {   0x1.f051783c766aep+23,   -0x1.769849f7f54cdp-31}, /* inverse centre 4/8, degree 31 */
    [193] = {   0x1.df5702accc411p+24,   -0x1.47471750814b9p-33}, /* inverse centre 4/8, degree 32 */
    [194] = {   0x1.cf72249ca272dp+25,     0x1.b253aa2ac7aep-29}, /* inverse centre 4/8, degree 33 */
    [195] = {   0x1.c0896e45f8d5fp+26,   -0x1.45f136b931a8fp-32}, /* inverse centre 4/8, degree 34 */
    [196] = {   0x1.b2866eab4431cp+27,    0x1.f72d4322d0412p-27}, /* inverse centre 4/8, degree 35 */
    [197] = {   0x1.a5554668f9ae9p+28,    0x1.c289a6085783ep-28}, /* inverse centre 4/8, degree 36 */
    [198] = {   0x1.98e44c9db33bfp+29,   -0x1.b3e6573434ee9p-25}, /* inverse centre 4/8, degree 37 */
    [199] = {   0x1.8d23c283b2928p+30,    0x1.9cd3cf954800dp-25}, /* inverse centre 4/8, degree 38 */
    [200] = {   0x1.8205930bddfc4p+31,    0x1.eaebe27a8fe26p-23}, /* inverse centre 4/8, degree 39 */
    [201] = {   0x1.777d1c5639f72p+32,   -0x1.0cbf867cc204ap-24}, /* inverse centre 4/8, degree 40 */
    [202] = {   0x1.6d7f01509c42dp+33,     0x1.e6008c01bf58p-21}, /* inverse centre 4/8, degree 41 */
    [203] = {   0x1.6401021967292p+34,   -0x1.d3302a891b4acp-20}, /* inverse centre 4/8, degree 42 */
    [204] = {   0x1.5af9da071aa59p+35,    0x1.b0694bbf65b14p-20}, /* inverse centre 4/8, degree 43 */
    [205] = {   0x1.5261226a9ecc3p+36,   -0x1.122f509c37831p-19}, /* inverse centre 4/8, degree 44 */
    [206] = {   0x1.4a2f394c79af3p+37,   -0x1.bb6e2d743d8c4p-18}, /* inverse centre 4/8, degree 45 */
    [207] = {   0x1.425d2b870b17ep+38,    0x1.121970a22362bp-16}, /* inverse centre 4/8, degree 46 */
    [208] = {   0x1.3ae4a1bb39864p+39,   -0x1.85dfdc59e1961p-15}, /* inverse centre 4/8, degree 47 */
    [209] = {   0x1.33bfcfb31a5bdp+40,    0x1.0a605b683c05dp-14}, /* inverse centre 4/8, degree 48 */
    [210] = {   0x1.2ce965d81e1a6p+41,    0x1.cf1016fafb088p-13}, /* inverse centre 4/8, degree 49 */
    [211] = {   0x1.265c8470ff22bp+42,   -0x1.549d29ffb79eep-12}, /* inverse centre 4/8, degree 50 */
    [212] = {   0x1.2014b067c4a47p+43,    0x1.26db1a700329dp-11}, /* inverse centre 4/8, degree 51 */
    [213] = {   0x1.1a0dc9621fd8cp+44,   -0x1.ef48a1714f4e6p-10}, /* inverse centre 4/8, degree 52 */
    [214] = {   0x1.144400fea6f7cp+45,    0x1.b185b1c5043a7p-11}, /* inverse centre 4/8, degree 53 */
    [215] = {   0x1.0eb3d3104a0d5p+46,    -0x1.e8368b272d81bp-8}, /* inverse centre 4/8, degree 54 */
    [216] = {   0x1.0959feb71386cp+47,    -0x1.3f7f387809774p-7}, /* inverse centre 4/8, degree 55 */
    [217] = {   0x1.0433803a0dc38p+48,     0x1.c6b5999795d05p-7}, /* inverse centre 4/8, degree 56 */
    [218] = {   0x1.fe7b171454cebp+48,       0x1.4f7cd21e34cp-6}, /* inverse centre 4/8, degree 57 */
    [219] = {   0x1.f4eb0eb2d3dd7p+49,     0x1.47e31f8b05b36p-6}, /* inverse centre 4/8, degree 58 */
    [220] = {   0x1.ebb21168bba44p+50,     0x1.a66bf5c3db852p-4}, /* inverse centre 4/8, degree 59 */
    [221] = {   0x1.e2cb9e1d17f8bp+51,     0x1.8e1e1fedf74cdp-4}, /* inverse centre 4/8, degree 60 */
    [222] = {   0x1.da33816893ed9p+52,     0x1.f3c65d44310d4p-4}, /* inverse centre 4/8, degree 61 */
    [223] = {   0x1.d1e5cf2cd0444p+53,     0x1.ab02704e24e55p-2}, /* inverse centre 4/8, degree 62 */
    [224] = {   0x1.c9dedccb0c284p+54,    -0x1.af18ce3f87124p-2}, /* inverse centre 4/8, degree 63 */
    [225] = {   0x1.c21b3be866309p+55,     0x1.efd70d9b5e1ccp+0}, /* inverse centre 4/8, degree 64 */
    [226] = {   0x1.ba97b5b032c96p+56,    -0x1.27a24ae659615p+2}, /* inverse centre 4/8, degree 65 */
    [227] = {   0x1.b3514686cde1bp+57,    -0x1.b0966eac62743p+3}, /* inverse centre 4/8, degree 66 */
    [228] = {   0x1.ac451a20f3e46p+58,     0x1.e1b46c8a7b3a4p+2}, /* inverse centre 4/8, degree 67 */
    [229] = {    0x1.a57087f51b85p+59,    -0x1.6c81d60598952p+3}, /* inverse centre 4/8, degree 68 */
};


/* Evaluate the inverse directly in the central range, avoiding a rounding-limited iterative solve. */
static qfloat_t error_inverse_central(qfloat_t x)
{
    if (qf_eq(x, QF_ZERO))
        return x;
    unsigned centre = (unsigned)(8 * x.hi + 0.5);
    if (!centre) {
        qfloat_t square = qf_sqr(x), polynomial = inverse_error_origin[21];
        for (unsigned n = 21; n > 0; --n)
            polynomial = qf_add(inverse_error_origin[n - 1], qf_mul(square, polynomial));
        return qf_mul(x, polynomial);
    }
    unsigned begin = inverse_error_offsets[centre - 1], end = inverse_error_offsets[centre];
    qfloat_t delta = qf_sub(x, qf_from_double(centre * 0.125));
    if (qf_eq(delta, QF_ZERO))
        return inverse_error_coefficients[begin];
    qfloat_t polynomial = inverse_error_coefficients[--end];
    while (end > begin)
        polynomial = qf_add(inverse_error_coefficients[--end], qf_mul(delta, polynomial));
    return polynomial;
}

/* Build and polish a machine-double starting estimate; all final refinement uses native double-double values. */
qfloat_t qf_erfinv_initial(qfloat_t x)
{
    qfloat_t magnitude = qf_abs(x);
    double value = magnitude.hi;
    if (value < 0x1p-26)
        return qf_from_double(copysign(value / QF_2_SQRTPI.hi, x.hi));

    bool complement = value > 0.75;
    double probability = (1.0 - value) - magnitude.lo;
    double logarithm = complement ? log(probability * (2.0 - probability)) : log1p(-value * value);
    double c = 2.0 / (QF_PI.hi * 0.147) + 0.5 * logarithm;
    double term = -logarithm / 0.147;
    /* Rationalise sqrt(c*c+term)-c so the seed does not cancel near zero. */
    double estimate = sqrt(term / (sqrt(c * c + term) + c));
    for (unsigned i = 0; i < 2; ++i) {
        double residual = complement ? erfc(estimate) - probability : erf(estimate) - value;
        double correction = residual / (QF_2_SQRTPI.hi * exp(-estimate * estimate));
        estimate += complement ? correction : -correction;
    }
    return qf_from_double(copysign(estimate, x.hi));
}

/* Share reduced Halley refinement, complementary residuals and constant-storage rounding-cycle detection. */
static qfloat_t error_inverse_refine(qfloat_t target, qfloat_t y, bool complement)
{
    qfloat_t one = QF_ONE;
    qfloat_t previous = y, checkpoint = y, best = y, best_error = QF_INF;
    unsigned cycle_span = 1, cycle_steps = 0;
    /* Since f''/f' = -2*y, the Halley correction is r/(1+y*r), where r=f/f'. */
    for (int i = 0; i < QF_ERFINV_HALLEY_MAX_STEPS; i++) {

        qfloat_t value = complement ? qf_erfc(y) : qf_erf(y);
        qfloat_t f = qf_sub(value, target);
        if (qf_isnan(f))
            return QF_NAN;
        if (qf_eq(f, QF_ZERO))
            return y;
        qfloat_t error = qf_abs(f);
        if (qf_lt(error, best_error)) {
            best = y;
            best_error = error;
        }

        /* f' = 2/sqrt(pi) * exp(-y^2) */
        qfloat_t y2 = qf_sqr(y);
        qfloat_t fp = qf_mul(QF_2_SQRTPI, qf_exp(qf_neg(y2)));

        qfloat_t ratio = qf_div(complement ? qf_neg(f) : f, fp);
        qfloat_t corr = qf_div(ratio, qf_add(one, qf_mul(y, ratio)));
        qfloat_t next = qf_sub(y, corr);
        if (qf_eq(next, y) || (i > 0 && qf_eq(next, previous)))
            return best;
        /* Power-of-two checkpoints detect longer deterministic rounding cycles with constant storage. */
        if (qf_eq(next, checkpoint))
            return best;
        if (++cycle_steps == cycle_span) {
            checkpoint = next;
            cycle_steps = 0;
            cycle_span *= 2;
        }
        previous = y;
        y = next;

        if (qf_abs(corr).hi < 1e-33)
            return y;
    }

    return best;
}

/* Evaluate inverse erf with central polynomials and rounding-aware tail refinement. */
qfloat_t qf_erfinv(qfloat_t x)
{
    if (qf_isnan(x))
        return QF_NAN;
    /* Domain check: erf(x) ∈ [-1,1] */
    if (x.hi <= -1.0 || x.hi >= 1.0)
        return QF_NAN;
    if (qf_eq(x, QF_ZERO))
        return x;

    qfloat_t magnitude = qf_abs(x);
    if (magnitude.hi < 0.5625) {
        qfloat_t result = error_inverse_central(magnitude);
        return qf_signbit(x) ? qf_neg(result) : result;
    }
    qfloat_t y = qf_erfinv_initial(x);

    if (qf_gt(magnitude, (qfloat_t){0.75, 0})) {
        qfloat_t result = error_inverse_refine(qf_sub(QF_ONE, magnitude), qf_abs(y), true);
        return qf_signbit(x) ? qf_neg(result) : result;
    }
    return error_inverse_refine(x, y, false);
}

/* Evaluate inverse erfc with shared central polynomials or direct refinement of the original probability. */
qfloat_t qf_erfcinv(qfloat_t x)
{
    if (qf_isnan(x))
        return QF_NAN;
    /* Domain: erfc(x) ∈ [0,2] */
    if (x.hi < 0.0 || x.hi > 2.0)
        return QF_NAN;

    /* Special cases */
    if (x.hi == 0.0)
        return QF_INF; /* erfcinv(0) = +∞ */

    if (x.hi == 2.0)
        return QF_NINF; /* erfcinv(2) = -∞ */

    bool negative = qf_gt(x, QF_ONE);
    qfloat_t probability = negative ? qf_sub(QF_TWO, x) : x;
    qfloat_t argument = qf_sub(QF_ONE, probability);
    if (argument.hi >= 1.0)
        return QF_NAN;
    if (argument.hi < 0.5625) {
        qfloat_t result = error_inverse_central(argument);
        return negative ? qf_neg(result) : result;
    }
    qfloat_t initial = qf_erfinv_initial(argument);
    qfloat_t result = qf_lt(probability, (qfloat_t){0.25, 0})
                          ? error_inverse_refine(probability, initial, true)
                          : error_inverse_refine(argument, initial, false);
    return negative ? qf_neg(result) : result;
}
