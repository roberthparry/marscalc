/**
 * @file numz_word_constants.c
 * @brief Exact compact byte seeds for odd word-radix inverses.
 *
 * Every odd byte has one inverse modulo 256. Indexing by the low odd byte
 * divided by two uses every slot; three Newton steps extend its eight correct
 * bits to a complete 64-bit inverse. Native and portable word kernels share
 * this immutable table, with no initialisation, ownership or precision state.
 */
#include <stdint.h>

#define MARS_NUMZ_WORDS_INTERNAL_ACCESS
#include "numz_words.h"

/* Exact modular products independently verify every seed in the word-kernel tests. */
const uint8_t numz_odd_inverse_bytes[128] = {
      1, 171, 205, 183,  57, 163, 197, 239, 241,  27,  61, 167,  41,  19,  53, 223,
    225, 139, 173, 151,  25, 131, 165, 207, 209, 251,  29, 135,   9, 243,  21, 191,
    193, 107, 141, 119, 249,  99, 133, 175, 177, 219, 253, 103, 233, 211, 245, 159,
    161,  75, 109,  87, 217,  67, 101, 143, 145, 187, 221,  71, 201, 179, 213, 127,
    129,  43,  77,  55, 185,  35,  69, 111, 113, 155, 189,  39, 169, 147, 181,  95,
     97,  11,  45,  23, 153,   3,  37,  79,  81, 123, 157,   7, 137, 115, 149,  63,
     65, 235,  13, 247, 121, 227,   5,  47,  49,  91, 125, 231, 105,  83, 117,  31,
     33, 203, 237, 215,  89, 195, 229,  15,  17,  59,  93, 199,  73,  51,  85, 255,
};
