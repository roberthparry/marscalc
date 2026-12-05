/**
 * @file format_mask_decimal.c
 * @brief Render compiled decimal and scientific placeholders through token-kind dispatch.
 *
 * Uses immutable grouping, required precision and exponent metadata resolved by the compiler. Per-call state
 * contains only coefficient digits, rounding and output positions; rendering does not classify source spellings.
 */
#include <stdint.h>
#include <string.h>

#include "format-t.h"
#define MARS_FORMAT_INTERNAL_ACCESS
#include "format_mask_internal.h"

void fmt_mask_round(char *digits, size_t *length, int *point, int keep)
{
    if (keep >= 0 && (size_t)keep >= *length)
        return;
    bool increment = keep >= 0 && digits[keep] >= '5';
    if (keep <= 0) {
        digits[0] = increment ? '1' : '0';
        digits[1] = '\0';
        *length = 1u;
        *point = increment ? *point + 1 : 1;
        return;
    }
    *length = (size_t)keep;
    digits[*length] = '\0';
    if (!increment)
        return;
    int at = keep - 1;
    while (at >= 0 && digits[at] == '9')
        digits[at--] = '0';
    if (at >= 0)
        ++digits[at];
    else {
        digits[0] = '1';
        ++*point;
    }
}

bool fmt_mask_append_unsigned(string_t *out, uint64_t value, size_t minimum)
{
    char digits[32];
    size_t first = sizeof(digits);
    do {
        digits[--first] = (char)('0' + value % 10u);
        value /= 10u;
    } while (value);
    while (sizeof(digits) - first < minimum) {
        if (string_append_char(out, '0') != 0)
            return false;
        --minimum;
    }
    return string_append_bytes(out, digits + first, sizeof(digits) - first) == 0;
}

static bool fx_group_digit(string_t *out, char digit, int right, const fmt_mask_t *plan,
                            const fmt_mask_section_t *section)
{
    if (string_append_char(out, digit) != 0)
        return false;
    if (!section->grouping || right <= 0)
        return true;
    if (plan->local_group) {
        unsigned primary = plan->primary_group, secondary = plan->secondary_group;
        return !primary || !secondary || (unsigned)right < primary ||
               ((unsigned)right - primary) % secondary != 0u ||
               string_append_cstr(out, plan->local_group) == 0;
    }
    return right % 3 != 0 || string_append_char(out, section->group_separator) == 0;
}

typedef struct {
    string_t *out;
    const fmt_mask_t *plan;
    const fmt_options_t *options;
    const fmt_mask_section_t *section;
    fmt_mask_fill_t *fill;
    const char *digits;
    size_t length;
    int point, exponent, last_fraction;
    unsigned integer_slot, fractional_slot;
    bool zero;
    fmt_error_t *error;
} fx_decimal_state_t;

typedef bool (*fx_decimal_fn)(fx_decimal_state_t *, const fmt_mask_token_t *);

static bool fx_decimal_integer_digit(fx_decimal_state_t *state, const fmt_mask_token_t *token)
{
    const fmt_mask_section_t *section = state->section;
    int index = state->point - (int)section->whole + (int)state->integer_slot;
    if (state->integer_slot++ == 0u && state->point > (int)section->whole && !state->zero) {
        for (int j = 0; j < state->point - (int)section->whole; ++j) {
            if (!fx_group_digit(state->out, fmt_mask_digit_at(state->digits, state->length, j),
                                state->point - j - 1, state->plan, section))
                return false;
        }
    }
    if (index >= 0 && index < state->point && !state->zero)
        return fx_group_digit(state->out, fmt_mask_digit_at(state->digits, state->length, index),
                               state->point - index - 1, state->plan, section);
    if (token->flags & FX_REQUIRED)
        return fx_group_digit(state->out, '0', (int)section->whole - (int)state->integer_slot,
                              state->plan, section);
    return !(token->flags & FX_RESERVED) || string_append_char(state->out, ' ') == 0;
}

static bool fx_decimal_fraction_digit(fx_decimal_state_t *state, const fmt_mask_token_t *token)
{
    unsigned slot = state->fractional_slot++;
    if ((int)slot <= state->last_fraction || (token->flags & FX_REQUIRED))
        return string_append_char(state->out, fmt_mask_digit_at(state->digits, state->length, state->point + (int)slot)) == 0;
    return !(token->flags & FX_RESERVED) || string_append_char(state->out, ' ') == 0;
}

static bool fx_decimal_run(fx_decimal_state_t *state, const fmt_mask_token_t *token, fx_decimal_fn digit)
{
    size_t count = token->repeat;
    if (token->repeat_kind != FX_REPEAT_FIXED &&
        !fmt_mask_repeat(state->options, token, state->point, state->fractional_slot, &count, state->error))
        return false;
    size_t omitted = 0u;
    if (!(token->flags & (FX_REQUIRED | FX_RESERVED))) {
        if (digit == fx_decimal_fraction_digit) {
            size_t available = state->last_fraction < (int)state->fractional_slot ? 0u :
                               (size_t)(state->last_fraction + 1) - state->fractional_slot;
            omitted = count > available ? count - available : 0u;
        } else {
            int leading = (int)state->section->whole - state->point - (int)state->integer_slot;
            size_t skip = state->zero ? count : leading > 0 ? (size_t)leading : 0u;
            omitted = skip > count ? count : skip;
            state->integer_slot += (unsigned)omitted;
        }
    }
    for (size_t i = 0u; i < count - omitted; ++i)
        if (!digit(state, token))
            return false;
    if (digit == fx_decimal_fraction_digit)
        state->fractional_slot += (unsigned)omitted;
    return true;
}

static bool fx_decimal_integer(fx_decimal_state_t *state, const fmt_mask_token_t *token)
{
    return fx_decimal_run(state, token, fx_decimal_integer_digit);
}

static bool fx_decimal_fraction(fx_decimal_state_t *state, const fmt_mask_token_t *token)
{
    return fx_decimal_run(state, token, fx_decimal_fraction_digit);
}

static bool fx_decimal_point(fx_decimal_state_t *state, const fmt_mask_token_t *token)
{
    (void)token;
    return state->plan->local_decimal ? string_append_cstr(state->out, state->plan->local_decimal) == 0 :
                                       string_append_char(state->out, '.') == 0;
}

static bool fx_decimal_exponent(fx_decimal_state_t *state, const fmt_mask_token_t *token)
{
    if (string_append_char(state->out, state->plan->code[token->start]) != 0)
        return false;
    if ((state->exponent < 0 || (token->flags & FX_POSITIVE_EXPONENT)) &&
        string_append_char(state->out, state->exponent < 0 ? '-' : '+') != 0)
        return false;
    uint64_t magnitude = (uint64_t)(state->exponent < 0 ? -state->exponent : state->exponent);
    return fmt_mask_append_unsigned(state->out, magnitude, state->section->exponent_digits);
}

static bool fx_decimal_ignore(fx_decimal_state_t *state, const fmt_mask_token_t *token)
{
    (void)state;
    (void)token;
    return true;
}

static bool fx_decimal_literal(fx_decimal_state_t *state, const fmt_mask_token_t *token)
{
    return fmt_mask_literal(state->out, state->plan, token, state->fill);
}

static int fx_last_fraction(const fmt_mask_section_t *section, const char *digits, size_t length, int point)
{
    int count = (int)length - point;
    if (count > (int)section->fractional)
        count = (int)section->fractional;
    while (count > (int)section->minimum_fraction && fmt_mask_digit_at(digits, length, point + count - 1) == '0')
        --count;
    if (count < (int)section->minimum_fraction)
        count = (int)section->minimum_fraction;
    return count - 1;
}

bool fmt_mask_fixed(string_t *out, const fmt_options_t *options, const fmt_mask_section_t *section,
                      char *digits, size_t length, int point, fmt_mask_fill_t *fill, fmt_error_t *error)
{
    const fmt_mask_t *plan = options->mask;
    fmt_mask_section_t resolved;
    if (section->counted) {
        if (!fmt_mask_counts(options, section, 0, &resolved, error))
            return false;
        section = &resolved;
    }
    static const fx_decimal_fn render[FX_KIND_COUNT] = {
        [FX_DOT]            = fx_decimal_point,
        [FX_COMMA]          = fx_decimal_ignore,
        [FX_EXPONENT]       = fx_decimal_exponent,
        [FX_TEXT]           = fx_decimal_ignore,
        [FX_GENERAL]        = fx_decimal_ignore,
        [FX_INTEGER_DIGIT]  = fx_decimal_integer,
        [FX_FRACTION_DIGIT] = fx_decimal_fraction,
    };
    bool scientific = section->exponent != SIZE_MAX;
    int exponent = 0;
    point += section->shift;
    if (scientific && digits[0] != '0') {
        unsigned whole = section->whole ? section->whole : 1u;
        exponent = point - 1;
        int remainder = exponent % (int)whole;
        if (remainder < 0)
            remainder += (int)whole;
        exponent -= remainder;
        point -= exponent;
    }
    if (section->counted && !fmt_mask_counts(options, section, point, &resolved, error))
        return false;
    fmt_mask_round(digits, &length, &point, point + (int)section->fractional);
    if (scientific && point > (int)section->whole) {
        exponent += (int)section->whole;
        point -= (int)section->whole;
    }
    if (section->counted && !fmt_mask_counts(options, section, point, &resolved, error))
        return false;
    fx_decimal_state_t state = {.out = out, .plan = plan, .section = section, .fill = fill,
        .digits = digits, .length = length, .point = point, .exponent = exponent, .zero = digits[0] == '0',
        .last_fraction = fx_last_fraction(section, digits, length, point), .options = options, .error = error};
    for (size_t i = section->first; i < section->first + section->count;) {
        const fmt_mask_token_t *token = &plan->tokens[i];
        fx_decimal_fn consume = render[token->kind];
        if (!(consume ? consume : fx_decimal_literal)(&state, token))
            return false;
        i = token->next;
    }
    return true;
}
