/**
 * @file qfloat_error.c
 * @brief Native double-double error functions and stable complementary tails.
 *
 * Evaluates small erf arguments with an odd polynomial and central erfc values with directly indexed Taylor
 * rows for the scaled complementary error function. A shared continued fraction handles the far tail, with
 * delayed exponent scaling to preserve subnormal probabilities, including standard normal CDF tails.
 * Coefficients were generated with 512-bit MPFR arithmetic; evaluation uses only native qfloat operations
 * and retains no mutable state.
 * Inverse functions are implemented separately in qfloat_error_inverse.c.
 */
#include <math.h>

#include "qfloat-t.h"

enum {
    QF_ERFC_CF_MAX_TERMS = 300
};

/* Exact Maclaurin coefficients (-1)^n / (n!*(2*n+1)), rounded at 512 bits. */
static const qfloat_t erf_coefficients[37] = {
    [  0] = {                  0x1p+0,                   0x0p+0}, /* erf 0, degree 0 */
    [  1] = {   -0x1.5555555555555p-2,   -0x1.5555555555555p-56}, /* erf 0, degree 1 */
    [  2] = {    0x1.999999999999ap-4,   -0x1.999999999999ap-58}, /* erf 0, degree 2 */
    [  3] = {   -0x1.8618618618618p-6,   -0x1.8618618618618p-60}, /* erf 0, degree 3 */
    [  4] = {    0x1.2f684bda12f68p-8,    0x1.2f684bda12f68p-62}, /* erf 0, degree 4 */
    [  5] = {  -0x1.8d3018d3018d3p-11,   -0x1.8d3018d3018d3p-71}, /* erf 0, degree 5 */
    [  6] = {   0x1.c01c01c01c01cp-14,    0x1.c01c01c01c01cp-74}, /* erf 0, degree 6 */
    [  7] = {  -0x1.bbd779334ef0bp-17,    0x1.4e65f77088199p-71}, /* erf 0, degree 7 */
    [  8] = {   0x1.87a00187a0018p-20,    0x1.e80061e80061fp-74}, /* erf 0, degree 8 */
    [  9] = {  -0x1.3777c55568ccdp-23,   -0x1.aaabe22270001p-79}, /* erf 0, degree 9 */
    [ 10] = {   0x1.c2e3054870b38p-27,   -0x1.d5bceb1cfc09cp-81}, /* erf 0, degree 10 */
    [ 11] = {  -0x1.2b67310aa9f3ap-30,   -0x1.0a97d2e29d0a6p-85}, /* erf 0, degree 11 */
    [ 12] = {   0x1.6f448e13e85e1p-34,   -0x1.7f9c97a441499p-90}, /* erf 0, degree 12 */
    [ 13] = {  -0x1.a289ee7e40f74p-38,    0x1.d70bcaede276bp-92}, /* erf 0, degree 13 */
    [ 14] = {    0x1.bd577e658d02p-42,    0x1.20ed35aaf6f95p-97}, /* erf 0, degree 14 */
    [ 15] = {  -0x1.bc6250fb14231p-46,    0x1.a5ccd0da9926p-100}, /* erf 0, degree 15 */
    [ 16] = {   0x1.a173a167fba4dp-50,  -0x1.4e2d0241b6a79p-104}, /* erf 0, degree 16 */
    [ 17] = {  -0x1.7271cbe5863ecp-54,  -0x1.12d42fe81b396p-108}, /* erf 0, degree 17 */
    [ 18] = {   0x1.377c2110f2083p-58,   0x1.98394fbf35b19p-117}, /* erf 0, degree 18 */
    [ 19] = {  -0x1.f1b4073b34a68p-63,   0x1.84a9e0b9a5e9bp-117}, /* erf 0, degree 19 */
    [ 20] = {   0x1.7abd72258fb6ep-67,    0x1.278087289058p-123}, /* erf 0, degree 20 */
    [ 21] = {  -0x1.13246abce1bddp-71,  -0x1.b85c8446def6cp-125}, /* erf 0, degree 21 */
    [ 22] = {   0x1.7e6b81382cd42p-76,   0x1.f8367249eb893p-131}, /* erf 0, degree 22 */
    [ 23] = {  -0x1.fd6bebd65107ap-81,  -0x1.64abb94b856f1p-135}, /* erf 0, degree 23 */
    [ 24] = {   0x1.45c0a838efe59p-85,  -0x1.423cdb5cc4cc3p-139}, /* erf 0, degree 24 */
    [ 25] = {  -0x1.909c9de3a31c5p-90,   0x1.889db7273c973p-145}, /* erf 0, degree 25 */
    [ 26] = {   0x1.da7460554e5dbp-95,   0x1.59a4d60d2d7dap-149}, /* erf 0, degree 26 */
    [ 27] = {  -0x1.0eef30fa10d2cp-99,   0x1.28594b7fcd32dp-153}, /* erf 0, degree 27 */
    [ 28] = {  0x1.2ac65385f79acp-104,   0x1.03fafe0077abep-161}, /* erf 0, degree 28 */
    [ 29] = { -0x1.3e81bb5701ac5p-109,   0x1.209a8bade2337p-164}, /* erf 0, degree 29 */
    [ 30] = {  0x1.4899fcdef0a8dp-114,  -0x1.aec1a99185f98p-173}, /* erf 0, degree 30 */
    [ 31] = { -0x1.486eea20c2656p-119,   0x1.9ae3d63d0a79fp-173}, /* erf 0, degree 31 */
    [ 32] = {  0x1.3e53defc4e233p-124,   0x1.d436dda5545e7p-178}, /* erf 0, degree 32 */
    [ 33] = { -0x1.2b778acc3dedfp-129,  -0x1.f264aece2ab96p-184}, /* erf 0, degree 33 */
    [ 34] = {  0x1.11ae81077a49ep-134,  -0x1.f8cb0d503e384p-189}, /* erf 0, degree 34 */
    [ 35] = {  -0x1.e6597092ccbfp-140,  -0x1.d930aabd4497fp-197}, /* erf 0, degree 35 */
    [ 36] = {  0x1.a47767f2a3c32p-145,   0x1.eb53c552fbc05p-201}, /* erf 0, degree 36 */
};

/* Packed Taylor rows for erfcx at integer centres 1..8; no unused coefficient slots.
 * The equation erfcx'(x) = 2*x*erfcx(x) - 2/sqrt(pi) generates the coefficients at 512 bits.
 * For half-unit neighbourhoods, degrees 50 at centres 1..3 have a uniform Gaussian-integral remainder bound.
 * At centres a >= 4, |c_n(a)| <= 1/(sqrt(pi)*a^(n+1)) bounds the remaining geometric tail.
 * All selected rows have an absolute truncation bound below 3e-40, including midpoint rounding. */
static const unsigned short erfcx_offsets[9] = {0, 51, 102, 153, 196, 235, 271, 305, 338};
static const qfloat_t erfcx_coefficients[338] = {
    [  0] = {    0x1.b5d8780f956b2p-2,    0x1.825447f231a67p-58}, /* erfcx centre 1, degree 0 */
    [  1] = {    -0x1.17c4e3f17c05p-2,   -0x1.66e6146f98132p-58}, /* erfcx centre 1, degree 1 */
    [  2] = {    0x1.3c27283c32cc4p-3,    0x1.b6e3382999356p-62}, /* erfcx centre 1, degree 2 */
    [  3] = {    -0x1.44837f8906fdp-4,   -0x1.b9f52be6a8aa5p-59}, /* erfcx centre 1, degree 3 */
    [  4] = {    0x1.33cad0ef5e9b8p-5,   -0x1.8318c4e17583bp-60}, /* erfcx centre 1, degree 4 */
    [  5] = {   -0x1.10fcf1b559187p-6,     0x1.a7fb054ec1d9p-62}, /* erfcx centre 1, degree 5 */
    [  6] = {    0x1.c8cb958c857e1p-8,   -0x1.0bc025e835e46p-65}, /* erfcx centre 1, degree 6 */
    [  7] = {   -0x1.6af2654e3638fp-9,   -0x1.af6a487e05965p-64}, /* erfcx centre 1, degree 7 */
    [  8] = {   0x1.135262e56a619p-10,    0x1.72ad692377ddep-64}, /* erfcx centre 1, degree 8 */
    [  9] = {  -0x1.9082234d572afp-12,   -0x1.4f88a9848a2b7p-67}, /* erfcx centre 1, degree 9 */
    [ 10] = {   0x1.184fc35020f16p-13,   -0x1.2539134828a5bp-67}, /* erfcx centre 1, degree 10 */
    [ 11] = {  -0x1.7ab1d3d921035p-15,    0x1.84b7a79070443p-70}, /* erfcx centre 1, degree 11 */
    [ 12] = {   0x1.ef08d0ef972c1p-17,    0x1.73a5046fb9079p-71}, /* erfcx centre 1, degree 12 */
    [ 13] = {  -0x1.39c475add2bb7p-18,    0x1.12cb2d6791b62p-72}, /* erfcx centre 1, degree 13 */
    [ 14] = {   0x1.82753dd30fc75p-20,    -0x1.ba3d058e46fdp-74}, /* erfcx centre 1, degree 14 */
    [ 15] = {  -0x1.cf4273acec58cp-22,    0x1.353288aaaa5d1p-78}, /* erfcx centre 1, degree 15 */
    [ 16] = {   0x1.0ea4a0e7d4b12p-23,   -0x1.a6e9dd039c572p-77}, /* erfcx centre 1, degree 16 */
    [ 17] = {  -0x1.34a5c6cc3e1e5p-25,    0x1.5dd2431fbd06fp-80}, /* erfcx centre 1, degree 17 */
    [ 18] = {   0x1.57f7705dd049dp-27,    0x1.e95850e617618p-83}, /* erfcx centre 1, degree 18 */
    [ 19] = {  -0x1.76ffdc2303724p-29,   -0x1.2ca3f4da86c77p-83}, /* erfcx centre 1, degree 19 */
    [ 20] = {   0x1.9058c221b2486p-31,    0x1.e514f19e39d74p-85}, /* erfcx centre 1, degree 20 */
    [ 21] = {  -0x1.a2ea2a1022dbbp-33,    0x1.1007cc802ed15p-89}, /* erfcx centre 1, degree 21 */
    [ 22] = {   0x1.adfd682b2530bp-35,    0x1.08d95ac3411d8p-89}, /* erfcx centre 1, degree 22 */
    [ 23] = {  -0x1.b146b21db4422p-37,    0x1.c5df0286c2c26p-91}, /* erfcx centre 1, degree 23 */
    [ 24] = {   0x1.ace4fa2fa02aep-39,    0x1.f86c248697bd8p-93}, /* erfcx centre 1, degree 24 */
    [ 25] = {  -0x1.a158e5d957512p-41,    0x1.51dc46cdd8d14p-96}, /* erfcx centre 1, degree 25 */
    [ 26] = {   0x1.8f749e6de556fp-43,   -0x1.834f904df900dp-98}, /* erfcx centre 1, degree 26 */
    [ 27] = {  -0x1.7846ce82367f4p-45,   -0x1.3846e1f06208ep-99}, /* erfcx centre 1, degree 27 */
    [ 28] = {   0x1.5d03557cf6882p-47,  -0x1.1f8930385b9dep-105}, /* erfcx centre 1, degree 28 */
    [ 29] = {  -0x1.3eec1bbca8ad8p-49,  -0x1.0c397ea4793adp-105}, /* erfcx centre 1, degree 29 */
    [ 30] = {   0x1.1f3c0f862f51ep-51,  -0x1.5b2b063f93d8ap-106}, /* erfcx centre 1, degree 30 */
    [ 31] = {  -0x1.fe2b8c16f13bfp-54,  -0x1.85fef990c972bp-109}, /* erfcx centre 1, degree 31 */
    [ 32] = {   0x1.beed3c06a254cp-56,  -0x1.17d5cae35a0dfp-111}, /* erfcx centre 1, degree 32 */
    [ 33] = {  -0x1.825d52813eb14p-58,   0x1.8d9901ccc9b73p-112}, /* erfcx centre 1, degree 33 */
    [ 34] = {   0x1.49ba4333209e8p-60,   0x1.bbbf64b62333ap-114}, /* erfcx centre 1, degree 34 */
    [ 35] = {  -0x1.15e19b28a6e43p-62,  -0x1.9fefceab4bdb4p-117}, /* erfcx centre 1, degree 35 */
    [ 36] = {   0x1.ceadf99e28b46p-65,   0x1.d4e613569f806p-119}, /* erfcx centre 1, degree 36 */
    [ 37] = {  -0x1.7c9ee43fcbc49p-67,  -0x1.555f627394bd9p-121}, /* erfcx centre 1, degree 37 */
    [ 38] = {   0x1.357e8734632b3p-69,  -0x1.79a32cdcdc5d8p-123}, /* erfcx centre 1, degree 38 */
    [ 39] = {  -0x1.f1a2e33260c7ep-72,   0x1.632d5cfd63039p-127}, /* erfcx centre 1, degree 39 */
    [ 40] = {   0x1.8ba9de168b505p-74,  -0x1.6be6f1ae70487p-128}, /* erfcx centre 1, degree 40 */
    [ 41] = {  -0x1.3732478d11223p-76,   0x1.1d0df6c021762p-131}, /* erfcx centre 1, degree 41 */
    [ 42] = {   0x1.e45d67ec9cffap-79,  -0x1.9f4ccbb20c7efp-134}, /* erfcx centre 1, degree 42 */
    [ 43] = {  -0x1.750fc846aee59p-81,   0x1.e9e2c6620bc1ep-136}, /* erfcx centre 1, degree 43 */
    [ 44] = {   0x1.1c6f9b87f54a6p-83,  -0x1.ded8c3ac32054p-137}, /* erfcx centre 1, degree 44 */
    [ 45] = {  -0x1.ad719b94e5cb5p-86,  -0x1.4674104a07788p-141}, /* erfcx centre 1, degree 45 */
    [ 46] = {   0x1.410d16607b38fp-88,   0x1.2e9bc66d04357p-143}, /* erfcx centre 1, degree 46 */
    [ 47] = {   -0x1.db7b02b4cd9ap-91,   0x1.63acc5e0fcb4ep-146}, /* erfcx centre 1, degree 47 */
    [ 48] = {   0x1.5cd2480d2cb24p-93,   0x1.cec1d436da656p-148}, /* erfcx centre 1, degree 48 */
    [ 49] = {  -0x1.fb2288be0d9e9p-96,  -0x1.fb30d449fdd76p-150}, /* erfcx centre 1, degree 49 */
    [ 50] = {   0x1.6d598e06ef5a3p-98,  -0x1.8f62cd595f66bp-152}, /* erfcx centre 1, degree 50 */
    [ 51] = {    0x1.058671b52c776p-2,   -0x1.3b83c701df899p-58}, /* erfcx centre 2, degree 0 */
    [ 52] = {   -0x1.b57034efd3f72p-4,   -0x1.599dc05b79862p-58}, /* erfcx centre 2, degree 1 */
    [ 53] = {    0x1.5672b9ea13de6p-5,    0x1.140b8472d6a36p-62}, /* erfcx centre 2, degree 2 */
    [ 54] = {   -0x1.fa9d3ac955d97p-7,    0x1.7b48087ae261dp-64}, /* erfcx centre 2, degree 3 */
    [ 55] = {    0x1.64907215a3c6ap-8,    0x1.d1af88b047d44p-63}, /* erfcx centre 2, degree 4 */
    [ 56] = {  -0x1.e028e8a56d08fp-10,   -0x1.fcc2ee0663ae9p-66}, /* erfcx centre 2, degree 5 */
    [ 57] = {   0x1.369ffa07ce05cp-11,    0x1.c353bc3e3e8b8p-65}, /* erfcx centre 2, degree 6 */
    [ 58] = {  -0x1.8382216846e2bp-13,    0x1.2e06dd1ce848dp-67}, /* erfcx centre 2, degree 7 */
    [ 59] = {   0x1.d37ba54eaa51cp-15,    0x1.695cab32cabf9p-69}, /* erfcx centre 2, degree 8 */
    [ 60] = {  -0x1.115cfdc8ca2ddp-16,   -0x1.8968896692629p-70}, /* erfcx centre 2, degree 9 */
    [ 61] = {   0x1.3697726fcd065p-18,   -0x1.0012fd1fa5d1ap-72}, /* erfcx centre 2, degree 10 */
    [ 62] = {   -0x1.57780d4867c2p-20,   -0x1.b7a45b583c3fbp-78}, /* erfcx centre 2, degree 11 */
    [ 63] = {   0x1.72491f74430e2p-22,   -0x1.26ad54ddf9a27p-79}, /* erfcx centre 2, degree 12 */
    [ 64] = {  -0x1.85b9d2994a69bp-24,   -0x1.7f7b98ae37f6dp-79}, /* erfcx centre 2, degree 13 */
    [ 65] = {   0x1.90f75735fb153p-26,    0x1.0f0fb34c55f6ep-81}, /* erfcx centre 2, degree 14 */
    [ 66] = {  -0x1.93b7caa70a648p-28,    0x1.19a6abb3255a4p-82}, /* erfcx centre 2, degree 15 */
    [ 67] = {   0x1.8e36e3c4ebc5fp-30,   -0x1.d749a10084aeep-84}, /* erfcx centre 2, degree 16 */
    [ 68] = {  -0x1.81264cbd53c6ap-32,    -0x1.12cf5454eb46p-86}, /* erfcx centre 2, degree 17 */
    [ 69] = {   0x1.6d94deeeae04ap-34,   -0x1.8f7413daa0919p-88}, /* erfcx centre 2, degree 18 */
    [ 70] = {  -0x1.54d09d178ec3fp-36,   -0x1.8a5a0f377648bp-92}, /* erfcx centre 2, degree 19 */
    [ 71] = {   0x1.38474d6b0a9ddp-38,   -0x1.9e6224d6c8aabp-94}, /* erfcx centre 2, degree 20 */
    [ 72] = {  -0x1.196915eab913ep-40,    0x1.fb4bca4071edap-97}, /* erfcx centre 2, degree 21 */
    [ 73] = {   0x1.f31f4cf94039dp-43,   -0x1.d02c352aaf153p-99}, /* erfcx centre 2, degree 22 */
    [ 74] = {  -0x1.b3d6fc4f0df8dp-45,  -0x1.fb88c8cf29336p-101}, /* erfcx centre 2, degree 23 */
    [ 75] = {   0x1.76efbe6cf6fc8p-47,   0x1.bb5a7779e9706p-101}, /* erfcx centre 2, degree 24 */
    [ 76] = {  -0x1.3dea62aecff91p-49,   0x1.e9f9a5ce4ac6dp-103}, /* erfcx centre 2, degree 25 */
    [ 77] = {   0x1.09d1e8b812763p-51,  -0x1.4e597d1263e7ap-105}, /* erfcx centre 2, degree 26 */
    [ 78] = {   -0x1.b68821f39e34p-54,  -0x1.c0791e2ccea38p-108}, /* erfcx centre 2, degree 27 */
    [ 79] = {   0x1.64ffb762ab398p-56,   0x1.2b93589d4b224p-111}, /* erfcx centre 2, degree 28 */
    [ 80] = {  -0x1.1eeea5cd8de4bp-58,  -0x1.bf8923557fd72p-112}, /* erfcx centre 2, degree 29 */
    [ 81] = {   0x1.c7895ee62b427p-61,   0x1.400ae37fc7c7ap-115}, /* erfcx centre 2, degree 30 */
    [ 82] = {  -0x1.6542b1b5b3c66p-63,  -0x1.ac7057a85ec07p-117}, /* erfcx centre 2, degree 31 */
    [ 83] = {   0x1.14e8060b515f4p-65,   0x1.a74adeae619d8p-121}, /* erfcx centre 2, degree 32 */
    [ 84] = {  -0x1.a85a89175b52fp-68,  -0x1.06d73db769cb3p-122}, /* erfcx centre 2, degree 33 */
    [ 85] = {    0x1.418a25377d41p-70,  -0x1.96602cb8f4ca3p-124}, /* erfcx centre 2, degree 34 */
    [ 86] = {  -0x1.e1fb5c4fbf724p-73,   0x1.b325cca86d5e9p-127}, /* erfcx centre 2, degree 35 */
    [ 87] = {   0x1.65696e7817cefp-75,   0x1.eef40b73d2c29p-129}, /* erfcx centre 2, degree 36 */
    [ 88] = {  -0x1.064aefa256172p-77,  -0x1.27cb1d476b409p-135}, /* erfcx centre 2, degree 37 */
    [ 89] = {   0x1.7d1426269c3bap-80,   0x1.fc16ded212f99p-137}, /* erfcx centre 2, degree 38 */
    [ 90] = {  -0x1.1216ceed6e006p-82,   0x1.02483cefc175cp-136}, /* erfcx centre 2, degree 39 */
    [ 91] = {   0x1.8674644ca1f8cp-85,  -0x1.fef4d5e2fb098p-139}, /* erfcx centre 2, degree 40 */
    [ 92] = {  -0x1.13794dd198356p-87,   0x1.61a0d37516f29p-141}, /* erfcx centre 2, degree 41 */
    [ 93] = {   0x1.8117fc05d82dcp-90,   0x1.d211a454ab551p-144}, /* erfcx centre 2, degree 42 */
    [ 94] = {  -0x1.0ab78729df7fep-92,   0x1.5fb054f4dba04p-147}, /* erfcx centre 2, degree 43 */
    [ 95] = {   0x1.6e290c4723888p-95,   0x1.e89fb52d3152ep-152}, /* erfcx centre 2, degree 44 */
    [ 96] = {  -0x1.f247de226276cp-98,   0x1.c497339925fc6p-152}, /* erfcx centre 2, degree 45 */
    [ 97] = {  0x1.50201cdc94c12p-100,   0x1.4b71c226de237p-154}, /* erfcx centre 2, degree 46 */
    [ 98] = { -0x1.c1a8981b5cb6bp-103,    0x1.fb67b594a647p-158}, /* erfcx centre 2, degree 47 */
    [ 99] = {  0x1.2a47f3c7a76f5p-105,  -0x1.3858bdbc22df4p-160}, /* erfcx centre 2, degree 48 */
    [100] = { -0x1.88836b62a87c2p-108,   0x1.0f2bf9ef666d5p-162}, /* erfcx centre 2, degree 49 */
    [101] = {  0x1.00320b6f58b8bp-110,  -0x1.d803861a2885dp-165}, /* erfcx centre 2, degree 50 */
    [102] = {    0x1.6e9827d229d2dp-3,   -0x1.90753de713593p-58}, /* erfcx centre 3, degree 0 */
    [103] = {   -0x1.bd6ae4d14b16fp-5,    0x1.8d8f420c8447ap-61}, /* erfcx centre 3, degree 1 */
    [104] = {    0x1.043fe1a98c0cdp-6,    0x1.281eb767906b3p-64}, /* erfcx centre 3, degree 2 */
    [105] = {   -0x1.259061ba85692p-8,   -0x1.21bdb98c85666p-68}, /* erfcx centre 3, degree 3 */
    [106] = {   0x1.409cc2ed3fefcp-10,    0x1.e396493a6ecffp-66}, /* erfcx centre 3, degree 4 */
    [107] = {  -0x1.53dec9d089553p-12,    0x1.5a87c551aad5bp-66}, /* erfcx centre 3, degree 5 */
    [108] = {   0x1.5e73930484ff6p-14,   -0x1.1188916163eaap-72}, /* erfcx centre 3, degree 6 */
    [109] = {  -0x1.6025103c19878p-16,    0x1.633d1dbbe5432p-70}, /* erfcx centre 3, degree 7 */
    [110] = {   0x1.595f1b5dc7671p-18,    -0x1.aaacb24a9313p-76}, /* erfcx centre 3, degree 8 */
    [111] = {  -0x1.4b1462864707cp-20,   -0x1.5abfd9c4447e2p-75}, /* erfcx centre 3, degree 9 */
    [112] = {   0x1.369904b6a06a6p-22,   -0x1.6f563d8358062p-78}, /* erfcx centre 3, degree 10 */
    [113] = {  -0x1.1d79145542174p-24,    0x1.9c5cd03dc973cp-78}, /* erfcx centre 3, degree 11 */
    [114] = {   0x1.01508e91d2429p-26,   -0x1.bc2a8886a7c74p-80}, /* erfcx centre 3, degree 12 */
    [115] = {  -0x1.c75206ebc6df2p-29,   -0x1.4a15657a2ee5ap-85}, /* erfcx centre 3, degree 13 */
    [116] = {   0x1.8bbf122afe8d1p-31,     0x1.3aeb3fd1c858p-85}, /* erfcx centre 3, degree 14 */
    [117] = {  -0x1.5227f1b2331c7p-33,    0x1.8c17a774e3458p-87}, /* erfcx centre 3, degree 15 */
    [118] = {   0x1.1c4239cab06f9p-35,   -0x1.3806052d1a67dp-89}, /* erfcx centre 3, degree 16 */
    [119] = {  -0x1.d671f9cbfb6c4p-38,   -0x1.c2a38df008056p-94}, /* erfcx centre 3, degree 17 */
    [120] = {   0x1.7f6ff232796e1p-40,    -0x1.cf2f7a9b0b3ap-94}, /* erfcx centre 3, degree 18 */
    [121] = {  -0x1.33fca8ac00972p-42,   -0x1.44af194b33e1p-100}, /* erfcx centre 3, degree 19 */
    [122] = {   0x1.e7d4a56b1cc23p-45,    0x1.384dcd77c77e4p-99}, /* erfcx centre 3, degree 20 */
    [123] = {  -0x1.7d1b2c9df9502p-47,  -0x1.8397ac487b391p-101}, /* erfcx centre 3, degree 21 */
    [124] = {   0x1.25d1d7354865fp-49,   0x1.36b46eeaca4adp-103}, /* erfcx centre 3, degree 22 */
    [125] = {  -0x1.bf47c626fd41ep-52,  -0x1.550c194efe9e8p-106}, /* erfcx centre 3, degree 23 */
    [126] = {   0x1.503d226719235p-54,   0x1.2454c79b8efccp-109}, /* erfcx centre 3, degree 24 */
    [127] = {  -0x1.f3759041b43bfp-57,   0x1.5da30e3182902p-111}, /* erfcx centre 3, degree 25 */
    [128] = {   0x1.6ea01e4af9f84p-59,   0x1.a30a8c5592ccdp-116}, /* erfcx centre 3, degree 26 */
    [129] = {  -0x1.0a0ff85713dc2p-61,   0x1.46bdd6fdc8a76p-117}, /* erfcx centre 3, degree 27 */
    [130] = {   0x1.7de4e4a86274fp-64,   0x1.c5e3c7cbb69b3p-120}, /* erfcx centre 3, degree 28 */
    [131] = {  -0x1.0f1f31dc8ae62p-66,   0x1.58ccd4eb21ba4p-120}, /* erfcx centre 3, degree 29 */
    [132] = {    0x1.7ce998065a34p-69,  -0x1.2a830d929bd89p-123}, /* erfcx centre 3, degree 30 */
    [133] = {  -0x1.08d5e0ba233f3p-71,  -0x1.25bf3a837ed28p-126}, /* erfcx centre 3, degree 31 */
    [134] = {   0x1.6c925ef57f893p-74,  -0x1.31558707d6cf1p-128}, /* erfcx centre 3, degree 32 */
    [135] = {  -0x1.f0f451e90582fp-77,  -0x1.9efe0c345bfcep-134}, /* erfcx centre 3, degree 33 */
    [136] = {   0x1.4f761e930a4b7p-79,  -0x1.362fe1226f494p-133}, /* erfcx centre 3, degree 34 */
    [137] = {  -0x1.c0a7bc4e27d87p-82,  -0x1.75f812f95d308p-136}, /* erfcx centre 3, degree 35 */
    [138] = {   0x1.2945b8d14d123p-84,   0x1.c2cc9c001879fp-138}, /* erfcx centre 3, degree 36 */
    [139] = {  -0x1.8666d27e94d47p-87,   0x1.cfcb0a6c77a44p-141}, /* erfcx centre 3, degree 37 */
    [140] = {   0x1.fc3313d0479cdp-90,   0x1.b196bc53704f4p-144}, /* erfcx centre 3, degree 38 */
    [141] = {  -0x1.47ebc3633e516p-92,  -0x1.67bfc80ded1a7p-147}, /* erfcx centre 3, degree 39 */
    [142] = {   0x1.a39d353c8e32ep-95,   0x1.112ba1f495bbcp-151}, /* erfcx centre 3, degree 40 */
    [143] = {  -0x1.0a3fb42c8aeaap-97,   0x1.1e7a5f3688a96p-156}, /* erfcx centre 3, degree 41 */
    [144] = {  0x1.4f20a7c7d865fp-100,   0x1.661b166e5c65fp-154}, /* erfcx centre 3, degree 42 */
    [145] = { -0x1.a27574db171efp-103,   0x1.48e2201264bbbp-158}, /* erfcx centre 3, degree 43 */
    [146] = {  0x1.03353ff0ff9abp-105,   0x1.4b4dcc4873532p-159}, /* erfcx centre 3, degree 44 */
    [147] = { -0x1.3ea72369bae7bp-108,   0x1.90d680b4b87dap-163}, /* erfcx centre 3, degree 45 */
    [148] = {  0x1.84c460730f589p-111,   0x1.ac1673ed7981cp-167}, /* erfcx centre 3, degree 46 */
    [149] = { -0x1.d6c829844f635p-114,   0x1.8b2d83ed9bfa7p-169}, /* erfcx centre 3, degree 47 */
    [150] = {  0x1.1af71681ecc47p-116,   0x1.1b4b73d4e8a77p-172}, /* erfcx centre 3, degree 48 */
    [151] = { -0x1.51b559a5b3fffp-119,  -0x1.6a2dd69e66627p-173}, /* erfcx centre 3, degree 49 */
    [152] = {  0x1.9030d9515f679p-122,   0x1.e158d1ac4f8ebp-178}, /* erfcx centre 3, degree 50 */
    [153] = {    0x1.18932bf08e154p-3,    0x1.0981aa12747cep-57}, /* erfcx centre 4, degree 0 */
    [154] = {   -0x1.094922737431ap-5,    0x1.645fe69a63741p-61}, /* erfcx centre 4, degree 1 */
    [155] = {    0x1.e9412fa33c74bp-8,    0x1.4cd1dc86acf65p-64}, /* erfcx centre 4, degree 2 */
    [156] = {  -0x1.b8b6382729f08p-10,    0x1.cc237a49a7dedp-67}, /* erfcx centre 4, degree 3 */
    [157] = {   0x1.8457bbe094219p-12,    0x1.971ccd5c072d7p-68}, /* erfcx centre 4, degree 4 */
    [158] = {  -0x1.4f2981c3bec5fp-14,   -0x1.2095660ec1447p-74}, /* erfcx centre 4, degree 5 */
    [159] = {   0x1.1ba135ef1c936p-16,   -0x1.47cc180d0d124p-71}, /* erfcx centre 4, degree 6 */
    [160] = {  -0x1.d727479814178p-19,   -0x1.71713362575d2p-73}, /* erfcx centre 4, degree 7 */
    [161] = {   0x1.806c9118943cdp-21,    0x1.1b0ad2426e427p-75}, /* erfcx centre 4, degree 8 */
    [162] = {  -0x1.345efaa8e3099p-23,   -0x1.82d807ff5d2fap-78}, /* erfcx centre 4, degree 9 */
    [163] = {   0x1.e6bd5c646e14dp-26,    0x1.70c5281197774p-80}, /* erfcx centre 4, degree 10 */
    [164] = {  -0x1.7a304883e8b54p-28,   -0x1.a8f11710cad28p-82}, /* erfcx centre 4, degree 11 */
    [165] = {   0x1.2178350163a98p-30,   -0x1.2b94faa6673bfp-85}, /* erfcx centre 4, degree 12 */
    [166] = {  -0x1.b4c54c5b2c88dp-33,    0x1.9015c30007aeep-87}, /* erfcx centre 4, degree 13 */
    [167] = {   0x1.44f4d61161ce3p-35,   -0x1.f5b5117c481dfp-89}, /* erfcx centre 4, degree 14 */
    [168] = {  -0x1.dd1309c360fa3p-38,    0x1.c5e0d34331595p-92}, /* erfcx centre 4, degree 15 */
    [169] = {   0x1.59ad44bec5445p-40,   -0x1.2c4a7daaf713fp-96}, /* erfcx centre 4, degree 16 */
    [170] = {  -0x1.eeac4f2068524p-43,   -0x1.047f3cd11fb36p-97}, /* erfcx centre 4, degree 17 */
    [171] = {   0x1.5da78433cb0b5p-45,   -0x1.84b2a2ef4cdedp-99}, /* erfcx centre 4, degree 18 */
    [172] = {  -0x1.e87beee71f3ffp-48,    0x1.dd00d94082e4p-103}, /* erfcx centre 4, degree 19 */
    [173] = {   0x1.5151c267248aap-50,   0x1.6e91d79c3f871p-104}, /* erfcx centre 4, degree 20 */
    [174] = {   -0x1.ccb14aaa9a8ap-53,   0x1.1ba5623e7cdecp-107}, /* erfcx centre 4, degree 21 */
    [175] = {   0x1.3731c8ee1527cp-55,  -0x1.7edb89817a4a6p-109}, /* erfcx centre 4, degree 22 */
    [176] = {  -0x1.9ffea0a868064p-58,  -0x1.c627621e94a5ep-112}, /* erfcx centre 4, degree 23 */
    [177] = {   0x1.1331419a58619p-60,   0x1.40b2e4a279725p-116}, /* erfcx centre 4, degree 24 */
    [178] = {  -0x1.6874268a657cbp-63,  -0x1.664b0f28c4069p-118}, /* erfcx centre 4, degree 25 */
    [179] = {   0x1.d385d0681bc11p-66,   0x1.7c13488e0d57fp-121}, /* erfcx centre 4, degree 26 */
    [180] = {  -0x1.2c4ecca6bcb48p-68,  -0x1.f6d245c92c458p-122}, /* erfcx centre 4, degree 27 */
    [181] = {   0x1.7e349ade901cbp-71,  -0x1.1413ba4e0ccc9p-125}, /* erfcx centre 4, degree 28 */
    [182] = {  -0x1.e202318202dd9p-74,    0x1.59833582aaa1p-129}, /* erfcx centre 4, degree 29 */
    [183] = {   0x1.2d3aaf2dfd2ebp-76,   0x1.5a3e068e1d906p-130}, /* erfcx centre 4, degree 30 */
    [184] = {  -0x1.7538cb000bbb9p-79,   0x1.eb594fbba8c9bp-134}, /* erfcx centre 4, degree 31 */
    [185] = {   0x1.ca7926b7dd43cp-82,  -0x1.575d2c17c1e9bp-137}, /* erfcx centre 4, degree 32 */
    [186] = {  -0x1.173e7b6cd396ap-84,  -0x1.74afc80fba586p-138}, /* erfcx centre 4, degree 33 */
    [187] = {   0x1.515f608d3f63fp-87,  -0x1.63442bb213a62p-150}, /* erfcx centre 4, degree 34 */
    [188] = {  -0x1.94535bf96d52fp-90,  -0x1.7d535380c8d52p-147}, /* erfcx centre 4, degree 35 */
    [189] = {   0x1.e0beecac90cfep-93,   0x1.18b2e880bbcd3p-148}, /* erfcx centre 4, degree 36 */
    [190] = {  -0x1.1b9809c03fdbbp-95,   0x1.d1541a9882ed8p-150}, /* erfcx centre 4, degree 37 */
    [191] = {   0x1.4c0b992237806p-98,  -0x1.55df25cfcb2cep-152}, /* erfcx centre 4, degree 38 */
    [192] = { -0x1.81dff6c21a9bep-101,  -0x1.49fcdc9b2ec2dp-156}, /* erfcx centre 4, degree 39 */
    [193] = {  0x1.bd252c03ba3afp-104,  -0x1.4dfac31515f84p-158}, /* erfcx centre 4, degree 40 */
    [194] = { -0x1.fdd259c24f973p-107,   0x1.2c1dac79867ccp-164}, /* erfcx centre 4, degree 41 */
    [195] = {  0x1.21e184c6f7851p-109,   0x1.c0567636f91f6p-166}, /* erfcx centre 4, degree 42 */
    [196] = {    0x1.c57239e943d1ap-4,   -0x1.0e682190858dbp-59}, /* erfcx centre 5, degree 0 */
    [197] = {   -0x1.5d843497d4f3ap-6,    0x1.31a2cf65a36e5p-60}, /* erfcx centre 5, degree 1 */
    [198] = {    0x1.08cf82b79a11cp-8,   -0x1.2511b126cf9f5p-63}, /* erfcx centre 5, degree 2 */
    [199] = {  -0x1.8abc198707c93p-11,    0x1.bea01ce59c745p-66}, /* erfcx centre 5, degree 3 */
    [200] = {   0x1.219f2c3353402p-13,   -0x1.bdb3e2e9bad3ap-69}, /* erfcx centre 5, degree 4 */
    [201] = {  -0x1.a2a81d24c9405p-16,   -0x1.660205e968662p-70}, /* erfcx centre 5, degree 5 */
    [202] = {   0x1.2a41152e3a546p-18,   -0x1.43da5e5bff101p-73}, /* erfcx centre 5, degree 6 */
    [203] = {   -0x1.a3193cf6de88p-21,   -0x1.baa92cacd9b8ap-75}, /* erfcx centre 5, degree 7 */
    [204] = {   0x1.228a789f79fadp-23,   -0x1.b4b758d03cdb8p-77}, /* erfcx centre 5, degree 8 */
    [205] = {  -0x1.8dabba3580677p-26,    0x1.148920d33bd4ap-81}, /* erfcx centre 5, degree 9 */
    [206] = {   0x1.0cc74e59d7da8p-28,    0x1.af60127d178bcp-83}, /* erfcx centre 5, degree 10 */
    [207] = {  -0x1.66f7d306f7c78p-31,    0x1.15d88b437bb61p-86}, /* erfcx centre 5, degree 11 */
    [208] = {   0x1.d9d9c4e5353e3p-34,    0x1.35a465a2de906p-89}, /* erfcx centre 5, degree 12 */
    [209] = {  -0x1.3539b11247658p-36,   -0x1.9006f8423310bp-92}, /* erfcx centre 5, degree 13 */
    [210] = {   0x1.8f2c228ac9217p-39,   -0x1.3ffd01dbd096ap-98}, /* erfcx centre 5, degree 14 */
    [211] = {  -0x1.fdcdb75163c0fp-42,    0x1.fb9efe46f1a8ap-97}, /* erfcx centre 5, degree 15 */
    [212] = {   0x1.422e3fdfab237p-44,   0x1.4a1c7674cffffp-100}, /* erfcx centre 5, degree 16 */
    [213] = {  -0x1.931dc1ca8e6bcp-47,   0x1.165d4c784a024p-102}, /* erfcx centre 5, degree 17 */
    [214] = {   0x1.f36f4c7964728p-50,   0x1.273ad1daf9cbep-104}, /* erfcx centre 5, degree 18 */
    [215] = {  -0x1.326c72824fa24p-52,   0x1.8ee9021b6c03dp-111}, /* erfcx centre 5, degree 19 */
    [216] = {   0x1.747f2aae694bep-55,  -0x1.d466e6cc7fe63p-110}, /* erfcx centre 5, degree 20 */
    [217] = {  -0x1.c0b09144e68b3p-58,  -0x1.532187874b694p-114}, /* erfcx centre 5, degree 21 */
    [218] = {   0x1.0bd3d12103828p-60,   0x1.19a0e70d69815p-114}, /* erfcx centre 5, degree 22 */
    [219] = {  -0x1.3cf44d848b90dp-63,  -0x1.7e97ace47fd71p-118}, /* erfcx centre 5, degree 23 */
    [220] = {   0x1.73e603a0ec2abp-66,  -0x1.3f454a6a9a141p-121}, /* erfcx centre 5, degree 24 */
    [221] = {  -0x1.b0bb1ae11e85ep-69,  -0x1.05784626b8ad1p-123}, /* erfcx centre 5, degree 25 */
    [222] = {   0x1.f367bf287b84ep-72,   0x1.c994985b116b8p-126}, /* erfcx centre 5, degree 26 */
    [223] = {  -0x1.1ddf705e61f3cp-74,   0x1.a3a40513e48eep-129}, /* erfcx centre 5, degree 27 */
    [224] = {   0x1.44b7e19802776p-77,   0x1.6d0e34b493838p-132}, /* erfcx centre 5, degree 28 */
    [225] = {  -0x1.6e0243d9f0284p-80,  -0x1.f01b60f08695ep-136}, /* erfcx centre 5, degree 29 */
    [226] = {   0x1.9970eb769b2bap-83,   0x1.3393a0a0a1601p-140}, /* erfcx centre 5, degree 30 */
    [227] = {  -0x1.c6a3e1cdaa041p-86,  -0x1.bdeca3dd3e18ap-140}, /* erfcx centre 5, degree 31 */
    [228] = {   0x1.f529f95843a45p-89,  -0x1.c105c958ca8d8p-143}, /* erfcx centre 5, degree 32 */
    [229] = {  -0x1.124141de0f02cp-91,   0x1.98f73f3371ae3p-146}, /* erfcx centre 5, degree 33 */
    [230] = {   0x1.2a0fd0f601a74p-94,   0x1.66bda22bf9683p-148}, /* erfcx centre 5, degree 34 */
    [231] = {  -0x1.41b48f9ab6c63p-97,  -0x1.4ab9f29ae3a1cp-154}, /* erfcx centre 5, degree 35 */
    [232] = {  0x1.58dfe0bd8c289p-100,  -0x1.2774f48eac01ap-154}, /* erfcx centre 5, degree 36 */
    [233] = {  -0x1.6f40799226a9p-103,   0x1.9f1de1ead0268p-159}, /* erfcx centre 5, degree 37 */
    [234] = {  0x1.84855365bc9e1p-106,  -0x1.306fa5282eecep-162}, /* erfcx centre 5, degree 38 */
    [235] = {    0x1.7c0348489d721p-4,    0x1.ca9cebb9a1c44p-58}, /* erfcx centre 6, degree 0 */
    [236] = {   -0x1.ed7f66d9d09fep-7,    0x1.3cc685f99d325p-62}, /* erfcx centre 6, degree 1 */
    [237] = {    0x1.3c7764a81f462p-9,    0x1.675df73cb722fp-66}, /* erfcx centre 6, degree 2 */
    [238] = {  -0x1.9106a7cd79e3bp-12,   -0x1.2f97e351415b6p-66}, /* erfcx centre 6, degree 3 */
    [239] = {   0x1.f64cd9c07b6b2p-15,    0x1.273a8d54bbfb6p-69}, /* erfcx centre 6, degree 4 */
    [240] = {  -0x1.370d0641775e1p-17,   -0x1.bcc774904bdbdp-75}, /* erfcx centre 6, degree 5 */
    [241] = {   0x1.7d0e03edae95dp-20,    0x1.3afe6ef789482p-74}, /* erfcx centre 6, degree 6 */
    [242] = {  -0x1.cde4cecce3438p-23,    0x1.2cbd6c9ddf741p-77}, /* erfcx centre 6, degree 7 */
    [243] = {   0x1.151346a02119cp-25,    0x1.c8c806df0df2dp-80}, /* erfcx centre 6, degree 8 */
    [244] = {  -0x1.491bb0cc0b77cp-28,    0x1.dec3290846814p-82}, /* erfcx centre 6, degree 9 */
    [245] = {   0x1.832019f46ccc7p-31,    0x1.5f84e91631512p-85}, /* erfcx centre 6, degree 10 */
    [246] = {    -0x1.c312c9ab5b9p-34,   -0x1.29deea80eea19p-88}, /* erfcx centre 6, degree 11 */
    [247] = {   0x1.04600e6a2b57bp-36,    0x1.55f3dbc7f72a8p-90}, /* erfcx centre 6, degree 12 */
    [248] = {   -0x1.29e5ec8a5b51p-39,    -0x1.931ecd1d614dp-94}, /* erfcx centre 6, degree 13 */
    [249] = {   0x1.51d7e4a83ead4p-42,  -0x1.6438280f39909p-101}, /* erfcx centre 6, degree 14 */
    [250] = {  -0x1.7bdde6ce46e71p-45,    0x1.450af33b55566p-99}, /* erfcx centre 6, degree 15 */
    [251] = {   0x1.a78bbc6c4bffcp-48,  -0x1.7598ad3f9cbbep-103}, /* erfcx centre 6, degree 16 */
    [252] = {  -0x1.d462a1cbb3fa4p-51,  -0x1.2611585e470fbp-105}, /* erfcx centre 6, degree 17 */
    [253] = {   0x1.00e9d20c839c9p-53,   0x1.02508b05484f6p-107}, /* erfcx centre 6, degree 18 */
    [254] = {  -0x1.17a15a0323923p-56,  -0x1.f51bc5b8b1bf5p-113}, /* erfcx centre 6, degree 19 */
    [255] = {   0x1.2e0529da9f92dp-59,   -0x1.eaa6c9b368aap-113}, /* erfcx centre 6, degree 20 */
    [256] = {  -0x1.43bfdf37e6f47p-62,  -0x1.13d61844cbc7fp-117}, /* erfcx centre 6, degree 21 */
    [257] = {   0x1.587bb11b53887p-65,  -0x1.8caf666b23dc9p-120}, /* erfcx centre 6, degree 22 */
    [258] = {  -0x1.6be4bf60e04eap-68,   0x1.81aae8d1cbf11p-124}, /* erfcx centre 6, degree 23 */
    [259] = {   0x1.7dab5db8e6f27p-71,   0x1.5fd72d096c4f9p-125}, /* erfcx centre 6, degree 24 */
    [260] = {  -0x1.8d864301059d9p-74,  -0x1.41975c84c8533p-130}, /* erfcx centre 6, degree 25 */
    [261] = {   0x1.9b34873bbeb2ap-77,   0x1.170398c6fffdfp-135}, /* erfcx centre 6, degree 26 */
    [262] = {  -0x1.a67f5cd19a82dp-80,  -0x1.651168254c3d2p-134}, /* erfcx centre 6, degree 27 */
    [263] = {   0x1.af3b751de84b7p-83,  -0x1.e20f2ed2f0ff2p-139}, /* erfcx centre 6, degree 28 */
    [264] = {  -0x1.b54a0454a02d5p-86,   0x1.4033d89b25d89p-140}, /* erfcx centre 6, degree 29 */
    [265] = {   0x1.b8995d4eab5b9p-89,   0x1.04adb3266b05cp-146}, /* erfcx centre 6, degree 30 */
    [266] = {  -0x1.b925227a512bep-92,   0x1.b0110e0b5a574p-146}, /* erfcx centre 6, degree 31 */
    [267] = {   0x1.b6f60dcbb9eabp-95,   0x1.928a03b54488ap-149}, /* erfcx centre 6, degree 32 */
    [268] = {  -0x1.b22155d75c0edp-98,   0x1.0f670af58aa1ep-152}, /* erfcx centre 6, degree 33 */
    [269] = {  0x1.aac7ba084e952p-101,   0x1.d3823bb05e2d5p-156}, /* erfcx centre 6, degree 34 */
    [270] = { -0x1.a11442fcd0e63p-104,   0x1.891d90624622cp-162}, /* erfcx centre 6, degree 35 */
    [271] = {    0x1.46dc6bf900f68p-4,   -0x1.9c3bae12ae446p-59}, /* erfcx centre 7, degree 0 */
    [272] = {   -0x1.6e4b45246f91fp-7,   -0x1.898336b5f9f53p-61}, /* erfcx centre 7, degree 1 */
    [273] = {   0x1.96a3de47d5b16p-10,   -0x1.9c29ba2476302p-64}, /* erfcx centre 7, degree 2 */
    [274] = {  -0x1.bf5070ee19215p-13,    0x1.f2c2235f8ae3cp-68}, /* erfcx centre 7, degree 3 */
    [275] = {   0x1.e7af6eeff686ep-16,   -0x1.f4caaaa96c7c2p-73}, /* erfcx centre 7, degree 4 */
    [276] = {  -0x1.078bfe34def6ep-18,    0x1.baf1f376476a7p-72}, /* erfcx centre 7, degree 5 */
    [277] = {   0x1.1a6f6b7a039edp-21,   -0x1.f428f0840c70ap-76}, /* erfcx centre 7, degree 6 */
    [278] = {  -0x1.2c2db9dd69fe3p-24,    0x1.292608a4da736p-79}, /* erfcx centre 7, degree 7 */
    [279] = {   0x1.3c768d846e064p-27,    0x1.fb0ae186568a6p-83}, /* erfcx centre 7, degree 8 */
    [280] = {  -0x1.4affe415df984p-30,    0x1.f8be8952ace2bp-84}, /* erfcx centre 7, degree 9 */
    [281] = {   0x1.57884c1084da7p-33,    0x1.aeb01b95c82efp-89}, /* erfcx centre 7, degree 10 */
    [282] = {  -0x1.61d8cbf93e3b2p-36,    0x1.43d43f2bc259bp-92}, /* erfcx centre 7, degree 11 */
    [283] = {   0x1.69c66644999cfp-39,    0x1.8adf0f406147ap-94}, /* erfcx centre 7, degree 12 */
    [284] = {  -0x1.6f332c3360af2p-42,   -0x1.ef20fb6b43789p-96}, /* erfcx centre 7, degree 13 */
    [285] = {   0x1.720ed7b39b8f7p-45,   0x1.330c77862c164p-102}, /* erfcx centre 7, degree 14 */
    [286] = {  -0x1.7256ea57380e1p-48,   0x1.6a478594940ffp-102}, /* erfcx centre 7, degree 15 */
    [287] = {   0x1.7016553a54194p-51,  -0x1.c9fdc2d38ef47p-106}, /* erfcx centre 7, degree 16 */
    [288] = {  -0x1.6b64b2f24ed28p-54,  -0x1.c525a078255a7p-109}, /* erfcx centre 7, degree 17 */
    [289] = {   0x1.646521106b959p-57,   0x1.e8e83b9a0148ap-111}, /* erfcx centre 7, degree 18 */
    [290] = {  -0x1.5b44ca357de28p-60,   0x1.f0ec9d323304fp-117}, /* erfcx centre 7, degree 19 */
    [291] = {   0x1.5039340a55fc3p-63,    0x1.94da51e32beep-117}, /* erfcx centre 7, degree 20 */
    [292] = {  -0x1.437e65a134b5bp-66,  -0x1.e3358e9dddac7p-121}, /* erfcx centre 7, degree 21 */
    [293] = {   0x1.3554fad8e7efdp-69,   0x1.d9e242ddb40eep-123}, /* erfcx centre 7, degree 22 */
    [294] = {  -0x1.2600386c09d29p-72,  -0x1.fa30f953288c2p-126}, /* erfcx centre 7, degree 23 */
    [295] = {   0x1.15c4328ca7286p-75,   0x1.4a4f078a062d5p-130}, /* erfcx centre 7, degree 24 */
    [296] = {  -0x1.04e4157597586p-78,   0x1.6808331085e9cp-132}, /* erfcx centre 7, degree 25 */
    [297] = {   0x1.e74138d64245bp-82,  -0x1.d5061e80985ebp-137}, /* erfcx centre 7, degree 26 */
    [298] = {  -0x1.c46d80e229412p-85,  -0x1.6dabfc482067dp-139}, /* erfcx centre 7, degree 27 */
    [299] = {   0x1.a1bd496f655e8p-88,  -0x1.8457491f2981bp-143}, /* erfcx centre 7, degree 28 */
    [300] = {  -0x1.7f95872f2e982p-91,  -0x1.3be647d2cd86dp-145}, /* erfcx centre 7, degree 29 */
    [301] = {   0x1.5e4eb81a139f7p-94,  -0x1.b5af860024a58p-148}, /* erfcx centre 7, degree 30 */
    [302] = {  -0x1.3e343a330e23cp-97,  -0x1.bbdcb6e609c79p-153}, /* erfcx centre 7, degree 31 */
    [303] = {  0x1.1f8414b59d008p-100,  -0x1.6c7ce0276c921p-156}, /* erfcx centre 7, degree 32 */
    [304] = {  -0x1.026f2717d46ap-103,   0x1.fa974f7353d2ap-158}, /* erfcx centre 7, degree 33 */
    [305] = {    0x1.1ea8c4009b459p-4,    0x1.e4fa709a9de5ep-59}, /* erfcx centre 8, degree 0 */
    [306] = {   -0x1.1a5881c7389ebp-7,    0x1.e22704079e787p-61}, /* erfcx centre 8, degree 1 */
    [307] = {   0x1.14108e58a9badp-10,    0x1.290f153b5ad9fp-64}, /* erfcx centre 8, degree 2 */
    [308] = {   -0x1.0bfde7c27b4ep-13,    0x1.de598b298dbd2p-67}, /* erfcx centre 8, degree 3 */
    [309] = {   0x1.0254d2c5cd9b8p-16,    0x1.da28193a25c3fp-71}, /* erfcx centre 8, degree 4 */
    [310] = {  -0x1.ee9dcc22bd4a9p-20,   -0x1.d480b7979c9e8p-78}, /* erfcx centre 8, degree 5 */
    [311] = {   0x1.d6521e127e5f4p-23,   -0x1.0aa6151c01fecp-79}, /* erfcx centre 8, degree 6 */
    [312] = {  -0x1.bc434a4da3182p-26,    0x1.259a3b64fabe5p-80}, /* erfcx centre 8, degree 7 */
    [313] = {   0x1.a0ed3c4db4724p-29,   -0x1.d0f49e205c161p-83}, /* erfcx centre 8, degree 8 */
    [314] = {  -0x1.84c7e38d421adp-32,   -0x1.7d8136d5ee1f1p-89}, /* erfcx centre 8, degree 9 */
    [315] = {    0x1.68447005b792p-35,   -0x1.07a191c2f655dp-94}, /* erfcx centre 8, degree 10 */
    [316] = {  -0x1.4bcb11cc1d7dep-38,    0x1.18209281eef97p-92}, /* erfcx centre 8, degree 11 */
    [317] = {   0x1.2fb942666b818p-41,    0x1.52f5d451f090bp-96}, /* erfcx centre 8, degree 12 */
    [318] = {  -0x1.1460979a89b4ap-44,   -0x1.c8c9f96d42645p-98}, /* erfcx centre 8, degree 13 */
    [319] = {   0x1.f40c33226a0fbp-48,  -0x1.0b4b52e603ffbp-103}, /* erfcx centre 8, degree 14 */
    [320] = {  -0x1.c1c422c160dabp-51,   0x1.1e4ae9c3d07ffp-106}, /* erfcx centre 8, degree 15 */
    [321] = {    0x1.9240830849a8p-54,   0x1.2ff96ddcc804ap-110}, /* erfcx centre 8, degree 16 */
    [322] = {  -0x1.65c0eedb09051p-57,  -0x1.b299642ba1d0fp-112}, /* erfcx centre 8, degree 17 */
    [323] = {   0x1.3c6ec85e3d6a3p-60,  -0x1.b3f42f12a2deap-114}, /* erfcx centre 8, degree 18 */
    [324] = {  -0x1.165f54204e2e9p-63,  -0x1.66c28e89c89b9p-117}, /* erfcx centre 8, degree 19 */
    [325] = {   0x1.e72c364bf62dcp-67,   0x1.dd4351c76d174p-121}, /* erfcx centre 8, degree 20 */
    [326] = {  -0x1.a80ee7594a457p-70,   0x1.e47c6a16a9263p-125}, /* erfcx centre 8, degree 21 */
    [327] = {   0x1.6f36286ca25f3p-73,  -0x1.773cef92df09cp-127}, /* erfcx centre 8, degree 22 */
    [328] = {  -0x1.3c5d31aa9b444p-76,   0x1.fa76613a35126p-130}, /* erfcx centre 8, degree 23 */
    [329] = {   0x1.0f2fceb57b3a6p-79,   0x1.1325e27202e06p-137}, /* erfcx centre 8, degree 24 */
    [330] = {  -0x1.ce9d8eeccd319p-83,  -0x1.ef0295b4e8f16p-137}, /* erfcx centre 8, degree 25 */
    [331] = {   0x1.88a7a9cf900f9p-86,  -0x1.19c370418f96ep-141}, /* erfcx centre 8, degree 26 */
    [332] = {  -0x1.4baa2b3547bddp-89,  -0x1.273381afa03cep-147}, /* erfcx centre 8, degree 27 */
    [333] = {   0x1.16cff99cb8512p-92,  -0x1.b3cd6ec80845ap-146}, /* erfcx centre 8, degree 28 */
    [334] = {  -0x1.d28ef39b03bfbp-96,  -0x1.6a055d1acc56dp-152}, /* erfcx centre 8, degree 29 */
    [335] = {   0x1.848ccb2c7b3dep-99,   0x1.fe1e9c595baa7p-155}, /* erfcx centre 8, degree 30 */
    [336] = { -0x1.42196d233be67p-102,  -0x1.396634ab1b8dep-158}, /* erfcx centre 8, degree 31 */
    [337] = {  0x1.09cd7824fd5dcp-105,   0x1.8970cf5c80394p-160}, /* erfcx centre 8, degree 32 */
};

/* The first omitted alternating term is below 2e-38 for |x| < 1.25. */
static qfloat_t erf_small(qfloat_t x)
{
    qfloat_t square = qf_sqr(x), polynomial = erf_coefficients[36];
    for (unsigned n = 36; n > 0; --n)
        polynomial = qf_add(erf_coefficients[n - 1], qf_mul(square, polynomial));
    return qf_mul(qf_mul(x, QF_2_SQRTPI), polynomial);
}

/* Integer-centred rows cover half-unit neighbourhoods, with truncation errors well below native rounding. */
static qfloat_t erfcx_central(qfloat_t x)
{
    unsigned centre = (unsigned)(x.hi + 0.5), begin = erfcx_offsets[centre - 1];
    unsigned end = erfcx_offsets[centre];
    qfloat_t delta = qf_sub(x, qf_from_double(centre));
    qfloat_t polynomial = erfcx_coefficients[--end];
    while (end > begin)
        polynomial = qf_add(erfcx_coefficients[--end], qf_mul(delta, polynomial));
    return polynomial;
}

/* The continued fraction is shared by erf and erfc, and used only beyond the central Taylor rows. */
static qfloat_t erfcx_tail(qfloat_t x)
{
    const qfloat_t tiny = {1e-300, 0};
    qfloat_t b = qf_add(qf_sqr(x), QF_HALF);
    qfloat_t c = {1e300, 0}, d = qf_div(QF_ONE, b), h = d;
    for (unsigned n = 1; n < QF_ERFC_CF_MAX_TERMS; ++n) {
        double coefficient = (double)n * (0.5 - n);
        b = qf_add(b, QF_TWO);
        d = qf_add(qf_mul_double(d, coefficient), b);
        if (fabs(d.hi) < tiny.hi)
            d = tiny;
        c = qf_add(qf_div(qf_from_double(coefficient), c), b);
        if (fabs(c.hi) < tiny.hi)
            c = tiny;
        d = qf_div(QF_ONE, d);
        qfloat_t change = qf_mul(d, c);
        h = qf_mul(h, change);
        if (change.hi == 1 && fabs(change.lo) < 1e-32)
            return qf_mul(qf_mul(QF_SQRT1ONPI, x), h);
    }
    return QF_NAN;
}

/* Round in units of the smallest subnormal, retaining the low limb when the high limb lands on a midpoint. */
static qfloat_t scale_tail(qfloat_t value, bool half)
{
    int exponent = half ? -513 : -512;
    qfloat_t scaled = {ldexp(value.hi, exponent), ldexp(value.lo, exponent)};
    if (scaled.hi >= 0x1p-1021)
        return scaled;
    qfloat_t units = {ldexp(value.hi, exponent + 1074), ldexp(value.lo, exponent + 1074)};
    double rounded = nearbyint(units.hi);
    qfloat_t remainder = qf_sub(units, qf_from_double(rounded));
    bool odd = fmod(rounded, 2) != 0;
    if (qf_gt(remainder, QF_HALF) || (odd && qf_eq(remainder, QF_HALF)))
        rounded += 1;
    else if (qf_lt(remainder, qf_neg(QF_HALF)) || (odd && qf_eq(remainder, qf_neg(QF_HALF))))
        rounded -= 1;
    return (qfloat_t){ldexp(rounded, -1074), 0};
}

/* Form the positive complementary probability without an overflowing positive exponential. */
static qfloat_t erfc_positive(qfloat_t x, bool half)
{
    if (x.hi >= 28)
        return QF_ZERO;
    qfloat_t scaled = x.hi < 8.5 ? erfcx_central(x) : erfcx_tail(x);
    qfloat_t exponent = qf_neg(qf_sqr(x));
    if (x.hi < 24) {
        qfloat_t result = qf_mul(scaled, qf_exp(exponent));
        return half ? (qfloat_t){0.5 * result.hi, 0.5 * result.lo} : result;
    }
    exponent = qf_add(exponent, qf_mul_double(QF_LN2, 512));
    return scale_tail(qf_mul(scaled, qf_exp(exponent)), half);
}

/* A near-one or near-two result has only one trailing double for the tail. Use its leading rounded value
 * directly, avoiding a second rounding through a quantised subnormal low limb of the full tail. */
static qfloat_t complement_tail(qfloat_t centre, qfloat_t tail)
{
    if (tail.hi == 0)
        return centre;
    if (tail.hi < 0x1p-60)
        return (qfloat_t){centre.hi, -tail.hi};
    return qf_sub(centre, tail);
}

/* Evaluate the real error function while preserving signed zero and complementary tails. */
qfloat_t qf_erf(qfloat_t x)
{
    if (qf_isnan(x) || qf_eq(x, QF_ZERO))
        return x;
    qfloat_t magnitude = qf_abs(x);
    if (qf_lt(magnitude, (qfloat_t){1.25, 0}))
        return erf_small(x);
    qfloat_t result = complement_tail(QF_ONE, erfc_positive(magnitude, false));
    return qf_signbit(x) ? qf_neg(result) : result;
}

/* Share erfc and half-erfc so the CDF factor is applied before final subnormal rounding. */
static qfloat_t erfc_value(qfloat_t x, bool half)
{
    if (qf_isnan(x))
        return QF_NAN;
    if (qf_eq(x, QF_ZERO))
        return half ? QF_HALF : QF_ONE;
    qfloat_t magnitude = qf_abs(x);
    if (qf_lt(magnitude, (qfloat_t){0.75, 0})) {
        qfloat_t result = qf_sub(QF_ONE, erf_small(x));
        return half ? (qfloat_t){0.5 * result.hi, 0.5 * result.lo} : result;
    }
    qfloat_t result = erfc_positive(magnitude, half);
    return qf_signbit(x) ? complement_tail(half ? QF_ONE : QF_TWO, result) : result;
}

/* Evaluate the complementary error function directly across central and representable tail values. */
qfloat_t qf_erfc(qfloat_t x)
{
    return erfc_value(x, false);
}

/* Apply the half-complement before tail rounding, preserving the smallest Gaussian probabilities. */
qfloat_t qf_normal_cdf(qfloat_t x)
{
    if (qf_isnan(x))
        return QF_NAN;
    if (qf_isinf(x))
        return qf_signbit(x) ? QF_ZERO : QF_ONE;
    return erfc_value(qf_mul(qf_neg(x), QF_SQRT_HALF), true);
}
