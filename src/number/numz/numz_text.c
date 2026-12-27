/**
 * @file numz_text.c
 * @brief Exact decimal output shared by inline and arbitrary-width integer storage.
 *
 * Single-word values render directly into their final allocation. Wider values
 * share the existing reciprocal word-division kernel with an immutable decimal
 * radix plan, rather than preparing a divisor or dividing separately for each
 * source word. Two-digit character packets avoid one division per decimal digit.
 * Larger magnitudes split recursively around exact powers of the decimal radix.
 * Their whole zero words are excluded from division and retained directly in the
 * remainder. One checked workspace holds powers, recursive results and division
 * scratch; base cases share the same chunk renderer as small values.
 * Input magnitudes remain borrowed and unchanged; only temporary digits and the
 * independently owned output are allocated. No concrete number layout is exposed.
 */
#include <errno.h>
#include <limits.h>
#include <stdlib.h>
#include <string.h>

#include "number-t.h"
#define MARS_NUMBER_INTEGER_INTERNAL_ACCESS
#include "number_integer.h"
#define MARS_NUMZ_WORDS_INTERNAL_ACCESS
#include "numz_words.h"
#define MARS_NUMZ_MULTIPLY_INTERNAL_ACCESS
#include "numz_multiply.h"
#define MARS_NUMZ_DIVIDE_INTERNAL_ACCESS
#include "numz_divide.h"

static const char decimal_pairs[] =
    "00010203040506070809" "10111213141516171819" "20212223242526272829" "30313233343536373839"
    "40414243444546474849" "50515253545556575859" "60616263646566676869" "70717273747576777879"
    "80818283848586878889" "90919293949596979899";

static const uint64_t decimal_powers[] = {
    UINT64_C(1), UINT64_C(10), UINT64_C(100), UINT64_C(1000), UINT64_C(10000), UINT64_C(100000),
    UINT64_C(1000000), UINT64_C(10000000), UINT64_C(100000000), UINT64_C(1000000000),
    UINT64_C(10000000000), UINT64_C(100000000000), UINT64_C(1000000000000), UINT64_C(10000000000000),
    UINT64_C(100000000000000), UINT64_C(1000000000000000), UINT64_C(10000000000000000),
    UINT64_C(100000000000000000), UINT64_C(1000000000000000000), UINT64_C(10000000000000000000)
};

/* The high digit of floor((2^192-1)/10^19) is one; these are its remaining digits. */
static const numz_word_reciprocal_t decimal_reciprocal = {
    .divisor = UINT64_C(10000000000000000000),
    .inverse_high = UINT64_C(0xd83c94fb6d2ac34a),
    .inverse_low = UINT64_C(0x5663d3c7a0d865ca),
    .shift = 0
};

static unsigned decimal_length(uint64_t word)
{
    unsigned estimate = (64u - (unsigned)__builtin_clzll(word | 1)) * 1233u >> 12;
    return estimate + ((word | 1) >= decimal_powers[estimate]);
}

static char *write_four_digits(char *end, uint32_t word)
{
    uint32_t quotient = word / 100, remainder = word - quotient * 100;
    memcpy(end - 4, decimal_pairs + 2 * quotient, 2);
    memcpy(end - 2, decimal_pairs + 2 * remainder, 2);
    return end - 4;
}

static char *write_short_digits(char *end, uint32_t word, unsigned width)
{
    if (width > 4) {
        uint32_t quotient = word / 10000;
        end = write_four_digits(end, word - quotient * 10000);
        word = quotient;
        width -= 4;
    }
    if (width == 4)
        return write_four_digits(end, word);
    if (width == 3) {
        uint32_t quotient = word / 100;
        memcpy(end - 2, decimal_pairs + 2 * (word - quotient * 100), 2);
        end -= 2;
        word = quotient;
        width -= 2;
    }
    if (width == 2) {
        memcpy(end - 2, decimal_pairs + 2 * word, 2);
        end -= 2;
    } else if (width) {
        *--end = (char)('0' + word);
    }
    return end;
}

static char *write_decimal_digits(char *end, uint64_t word, unsigned width)
{
    while (width > 8) {
        uint64_t quotient = word / UINT64_C(100000000);
        end = write_short_digits(end, (uint32_t)(word - quotient * UINT64_C(100000000)), 8);
        word = quotient;
        width -= 8;
    }
    return write_short_digits(end, (uint32_t)word, width);
}

static char *single_word_text(uint64_t word, bool negative)
{
    negative = negative && word;
    size_t length = decimal_length(word) + negative;
    char *text = malloc(length + 1);
    if (!text) {
        errno = ENOMEM;
        return NULL;
    }
    text[length] = 0;
    write_decimal_digits(text + length, word, (unsigned)(length - negative));
    if (negative)
        text[0] = '-';
    return text;
}

static char *write_magnitude_chunks(const uint64_t *input, size_t count, char *position, uint64_t *words)
{
    if (count <= 1)
        return write_decimal_digits(position, count ? input[0] : 0, decimal_length(count ? input[0] : 0));
    if (count == 2) {
        uint64_t high = input[1] >= decimal_reciprocal.divisor;
        numz_digit_division_t part = numz_divide_digit(input[1] - high * decimal_reciprocal.divisor,
                                                     input[0], decimal_reciprocal.divisor);
        position = write_decimal_digits(position, part.remainder, 19);
        if (high) {
            part = numz_divide_digit(high, part.quotient, decimal_reciprocal.divisor);
            position = write_decimal_digits(position, part.remainder, 19);
        }
        return write_decimal_digits(position, part.quotient, decimal_length(part.quotient));
    }
    memcpy(words, input, count * sizeof(*words));
    while (count > 1) {
        size_t remaining = count & ~(size_t)1;
        uint64_t prefix = 0;
        if (remaining != count) {
            uint64_t high = words[count - 1], quotient = high >= decimal_reciprocal.divisor;
            words[count - 1] = quotient;
            prefix = high - quotient * decimal_reciprocal.divisor;
        }
        numz_word_division_t part = numz_divide_prepared_pairs(words, words, count, remaining, prefix,
                                                              &decimal_reciprocal);
        count = part.quotient_count;
        position = write_decimal_digits(position, part.remainder, 19);
    }
    return write_decimal_digits(position, words[0], decimal_length(words[0]));
}

/* Share the native chunk renderer with short exact output without allocating a temporary C buffer. */
int numz_decimal_buffer(const uint64_t *words, size_t count, bool negative, char output[42])
{
    if (!output || count > 2 || (count && !words)) { errno = EINVAL; return -1; }
    while (count && !words[count - 1]) --count;
    char temporary[42], *end = temporary + sizeof(temporary) - 1;
    uint64_t scratch[2];
    *end = '\0';
    char *start = write_magnitude_chunks(words, count, end, scratch);
    if (count && negative) *--start = '-';
    size_t length = (size_t)(end - start);
    memcpy(output, start, length + 1);
    return (int)length;
}

static char *many_word_text(const uint64_t *input, size_t count, bool negative)
{
    size_t capacity = count * 20 + 2;
    char *text = malloc(capacity);
    if (!text) {
        errno = ENOMEM;
        return NULL;
    }
    uint64_t words[32];
    char *end = text + capacity, *position = end - 1;
    *position = 0;
    position = write_magnitude_chunks(input, count, position, words);
    if (negative)
        *--position = '-';
    memmove(text, position, (size_t)(end - position));
    return text;
}

/* Powers and spans borrow one conversion's workspace; none outlive its output construction. */
typedef struct {
    uint64_t *words;
    size_t count;
    size_t digits;
} decimal_power_t;

typedef size_t (*decimal_divide_t)(uint64_t *, uint64_t *, const uint64_t *, size_t,
                                  const uint64_t *, size_t, uint64_t *, size_t *);

static const decimal_divide_t decimal_dividers[] = {
    [0] = numz_divide_magnitudes,
    [1] = numz_divide_recursive
};

static size_t simple_power_square(uint64_t *output, const uint64_t *input, size_t count, uint64_t *workspace)
{
    (void)workspace;
    return 2 * count - (numz_words_square(output, input, count) == 0);
}

typedef size_t (*decimal_square_t)(uint64_t *, const uint64_t *, size_t, uint64_t *);

static const decimal_square_t decimal_squares[] = {
    [0] = simple_power_square,
    [1] = numz_multiply_square
};

static char *write_magnitude_split(const uint64_t *input, size_t count, char *end,
                                   const decimal_power_t *powers, size_t level,
                                   uint64_t *frames, uint64_t *scratch)
{
    if (count <= 8)
        return write_magnitude_chunks(input, count, end, frames);
    while (powers[level].count > count / 2)
        --level;
    const decimal_power_t *power = &powers[level];
    size_t m = power->count, low = power->digits / 64;
    uint64_t *quotient = frames, *remainder = quotient + count - m + 1;
    uint64_t *next = remainder + m;
    size_t nr = 0;
    /* 10^digits contains exactly digits trailing zero bits. Keep its full zero words out of the quotient work. */
    memcpy(remainder, input, low * sizeof(*remainder));
    size_t nq = decimal_dividers[m - low >= 64](quotient, remainder + low, input + low, count - low,
                                                power->words + low, m - low, scratch, &nr);
    nr += nr ? low : 0;
    if (!nr) {
        nr = low;
        while (nr && !remainder[nr - 1])
            --nr;
    }
    write_magnitude_split(remainder, nr, end, powers, level, next, scratch);
    return write_magnitude_split(quotient, nq, end - power->digits, powers, level, next, scratch);
}

static char *recursive_word_text(const uint64_t *input, size_t count, bool negative)
{
    size_t limit = SIZE_MAX / sizeof(uint64_t);
    if (count > (limit - 194) / 12) {
        errno = EOVERFLOW;
        return NULL;
    }
    size_t algorithms = numz_divide_recursive_storage_words(count);
    size_t retained = 10 * count + 192;
    if (algorithms == SIZE_MAX || algorithms > limit - retained) {
        errno = EOVERFLOW;
        return NULL;
    }
    size_t capacity = count * 20 + 2;
    char *text = malloc(capacity);
    uint64_t *storage = malloc((retained + algorithms) * sizeof(*storage));
    if (!text || !storage) {
        free(text);
        free(storage);
        errno = ENOMEM;
        return NULL;
    }
    /* Power capacities form a geometric sum below 2n+64. Recursive children consume less than 8n+128 words. */
    uint64_t *frames = storage + 2 * count + 64;
    uint64_t *scratch = frames + 8 * count + 128;
    decimal_power_t powers[sizeof(size_t) * CHAR_BIT];
    storage[0] = decimal_reciprocal.divisor;
    powers[0] = (decimal_power_t){storage, 1, 19};
    uint64_t *available = storage + 1;
    size_t level = 0;
    while (powers[level].count <= count / 4) {
        const decimal_power_t *previous = &powers[level];
        size_t words = 2 * previous->count;
        size_t needed = numz_square_workspace_words(previous->count);
        size_t used = decimal_squares[needed != SIZE_MAX && needed <= algorithms](available, previous->words,
                                                                                 previous->count, scratch);
        powers[level + 1] = (decimal_power_t){available, used, 2 * previous->digits};
        available += words;
        ++level;
    }
    memset(text, '0', capacity - 1);
    char *end = text + capacity - 1;
    *end = 0;
    char *position = write_magnitude_split(input, count, end, powers, level, frames, scratch);
    if (negative)
        *--position = '-';
    memmove(text, position, (size_t)(end - position) + 1);
    free(storage);
    return text;
}

/* Share exact decimal rendering without exposing a concrete integer representation. */
char *numz_decimal_text(const uint64_t *words, size_t count, bool negative)
{
    if (!words && count) {
        errno = EINVAL;
        return NULL;
    }
    if (count > (SIZE_MAX - 2) / 20) {
        errno = EOVERFLOW;
        return NULL;
    }
    while (count && !words[count - 1])
        --count;
    if (count <= 1)
        return single_word_text(count ? words[0] : 0, negative);
    return count <= 32 ? many_word_text(words, count, negative) : recursive_word_text(words, count, negative);
}
