/**
 * @file numz_multiply_fft_fermat_mod.c
 * @brief Exact modular point products through independent full and three-block reductions.
 *
 * With x=2^(64h), x^3+1 factors as (x+1)(x^2-x+1). One scalar product and
 * three quadratic products recover the three negacyclic coefficients by an
 * exact division by three. Signed temporary spans preserve every intermediate
 * bit; final reduction produces the canonical Fermat residue. Other sizes use
 * a full product. All strategy tables and scratch remain private and borrowed.
 */
#include <stdlib.h>
#include <string.h>

#define MARS_NUMZ_WORDS_INTERNAL_ACCESS
#include "numz_words.h"
#define MARS_NUMZ_MULTIPLY_INTERNAL_ACCESS
#include "numz_multiply.h"
#define MARS_NUMZ_MULTIPLY_FFT_FERMAT_INTERNAL_ACCESS
#include "numz_multiply_fft_fermat.h"

typedef struct {
    uint64_t *words;
    size_t count;
    bool negative;
} signed_span_t;

typedef struct {
    size_t (*scratch)(size_t words);
    void (*product)(uint64_t *output, const uint64_t *left, const uint64_t *right,
                    size_t words, bool square, uint64_t *workspace);
} modular_strategy_t;

static size_t normalised_count(const uint64_t *input, size_t count)
{
    while (count && !input[count - 1])
        --count;
    return count;
}

static uint64_t add_small(uint64_t *output, size_t count, uint64_t addend)
{
    uint64_t first = output[0];
    output[0] += addend;
    if (output[0] >= first)
        return 0;
    for (size_t i = 1; i < count; ++i)
        if (++output[i])
            return 0;
    return 1;
}

static void reduce_product(uint64_t *output, const uint64_t *product, size_t words, bool negative)
{
    uint64_t borrow = numz_words_sub(output, product, product + words, words);
    output[words] = borrow ? add_small(output, words, 1) : 0;
    if (!negative)
        return;
    if (output[words]) {
        memset(output, 0, (words + 1) * sizeof(*output));
        output[0] = 1;
    } else if (normalised_count(output, words)) {
        for (size_t i = 0; i < words; ++i)
            output[i] = ~output[i];
        output[words] = add_small(output, words, 2);
    }
}

static size_t full_scratch(size_t words)
{
    if (words > (SIZE_MAX - 1) / 2)
        return SIZE_MAX;
    size_t multiply = numz_multiply_workspace_words(words, words), square = numz_square_workspace_words(words);
    size_t kernel = multiply > square ? multiply : square, fixed = 2 * words + 1;
    return kernel == SIZE_MAX || kernel > SIZE_MAX - fixed ? SIZE_MAX : fixed + kernel;
}

static void full_product(uint64_t *output, const uint64_t *left, const uint64_t *right,
                          size_t words, bool square, uint64_t *workspace)
{
    size_t na = normalised_count(left, words), used;
    if (square)
        used = numz_multiply_square(workspace, left, na, workspace + 2 * words + 1);
    else {
        size_t nb = normalised_count(right, words);
        used = numz_multiply_words(workspace, left, na, right, nb, workspace + 2 * words + 1);
    }
    /* The kernel writes its complete significant result; only the unused reduction tail needs zero padding. */
    if (used < 2 * words)
        memset(workspace + used, 0, (2 * words - used) * sizeof(*workspace));
    reduce_product(output, workspace, words, false);
}

static void signed_add(signed_span_t *output, const signed_span_t *input, bool subtract)
{
    if (!input->count)
        return;
    bool sign = input->negative ^ subtract;
    if (!output->count) {
        memcpy(output->words, input->words, input->count * sizeof(*input->words));
        output->count = input->count;
        output->negative = sign;
    } else if (output->negative == sign) {
        output->count = numz_multiply_add_spans(output->words, output->words, output->count,
                                               input->words, input->count);
    } else {
        bool less;
        output->count = numz_multiply_difference(output->words, output->words, output->count,
                                                input->words, input->count, &less);
        output->negative ^= less;
        if (!output->count)
            output->negative = false;
    }
}

static signed_span_t evaluate(uint64_t *output, const uint64_t *input, size_t h, unsigned point)
{
    signed_span_t result = {output, 0, false};
    size_t n0 = normalised_count(input, h), n1 = normalised_count(input + h, h);
    size_t n2 = normalised_count(input + 2 * h, h);
    if (point == 0) {
        result.count = numz_multiply_difference(output, input, n0, input + 2 * h, n2, &result.negative);
    } else if (point == 1) {
        result.count = numz_multiply_add_spans(output, input + h, n1, input + 2 * h, n2);
    } else if (point == 2) {
        result.count = numz_multiply_add_spans(output, input, n0, input + h, n1);
    } else {
        result.count = numz_multiply_add_spans(output, input, n0, input + 2 * h, n2);
        bool negative;
        result.count = numz_multiply_difference(output, output, result.count, input + h, n1, &negative);
        result.negative = negative;
    }
    return result;
}

static size_t three_scratch(size_t words)
{
    size_t h = words / 3;
    if (words > (SIZE_MAX - 32) / 10)
        return SIZE_MAX;
    size_t kernel = numz_multiply_workspace_words(h + 1, h + 1), square = numz_square_workspace_words(h + 1);
    if (square > kernel)
        kernel = square;
    size_t fixed = 2 * (h + 2) + 4 * (2 * h + 4) + 2 * (2 * words + 2);
    return kernel == SIZE_MAX || kernel > SIZE_MAX - fixed ? SIZE_MAX : fixed + kernel;
}

static void three_product(uint64_t *output, const uint64_t *left, const uint64_t *right,
                           size_t words, bool square, uint64_t *workspace)
{
    size_t h = words / 3, evaluation = h + 2, capacity = 2 * h + 4, wide = 2 * words + 2;
    uint64_t *a = workspace, *b = a + evaluation, *results = b + evaluation;
    uint64_t *composed = results + 4 * capacity, *shifted = composed + wide, *child = shifted + wide;
    signed_span_t products[4];
    for (unsigned point = 0; point < 4; ++point) {
        signed_span_t x = evaluate(a, left, h, point), y = square ? x : evaluate(b, right, h, point);
        uint64_t *destination = results + point * capacity;
        size_t count = square ? numz_multiply_square(destination, x.words, x.count, child)
                              : numz_multiply_words(destination, x.words, x.count, y.words, y.count, child);
        products[point] = (signed_span_t){destination, count, count && (x.negative ^ y.negative)};
    }
    /* c2=(P+p1+p2-2p0)/3; c0=p0-p1+c2; c1=p2-p0-c2. */
    signed_span_t *p0 = &products[0], *c0 = &products[1], *c1 = &products[2], *c2 = &products[3];
    signed_add(c2, c0, false);
    signed_add(c2, c1, false);
    signed_add(c2, p0, true);
    signed_add(c2, p0, true);
    if (c2->negative)
        abort();
    c2->count = numz_multiply_divide_three_exact(c2->words, c2->count);
    c0->negative = c0->count != 0;
    signed_add(c0, p0, false);
    signed_add(c0, c2, false);
    signed_add(c1, p0, true);
    signed_add(c1, c2, true);
    signed_span_t combined = {composed, 0, false};
    const signed_span_t *coefficients[] = {c0, c1, c2};
    for (size_t i = 0; i < 3; ++i) {
        const signed_span_t *coefficient = coefficients[i];
        if (!coefficient->count)
            continue;
        size_t offset = i * h;
        memset(shifted, 0, offset * sizeof(*shifted));
        memcpy(shifted + offset, coefficient->words, coefficient->count * sizeof(*shifted));
        signed_span_t term = {shifted, offset + coefficient->count, coefficient->negative};
        signed_add(&combined, &term, false);
    }
    memset(composed + combined.count, 0, (2 * words - combined.count) * sizeof(*composed));
    reduce_product(output, composed, words, combined.negative);
}

static const modular_strategy_t strategies[] = {
    {full_scratch,  full_product},
    {three_scratch, three_product}
};

static size_t strategy_index(size_t words, bool square)
{
    return words >= (square ? 144 : 72) && words % 3 == 0;
}

/* Query the same strategy that executes the modular point product. */
size_t numz_multiply_fft_fermat_mod_workspace_words(size_t words)
{
    if (!words)
        return SIZE_MAX;
    size_t multiply = strategies[strategy_index(words, false)].scratch(words);
    size_t square = strategies[strategy_index(words, true)].scratch(words);
    return multiply > square ? multiply : square;
}

/* Preserve complete low-word operands before publishing an aliased canonical residue. */
void numz_multiply_fft_fermat_mod(uint64_t *output, const uint64_t *left, const uint64_t *right,
                                  size_t words, bool square, uint64_t *workspace)
{
    strategies[strategy_index(words, square)].product(output, left, right, words, square, workspace);
}
