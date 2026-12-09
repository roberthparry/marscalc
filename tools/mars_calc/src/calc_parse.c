/**
 * @file calc_parse.c
 * @brief Bounded numeric Pratt parser for desktop calculator input.
 *
 * Evaluates precedence, right-associative powers, exact fractions, mixed numbers, unary signs, postfix percentages,
 * implicit multiplication and numeric calls directly through libmarscalc. There are no symbolic nodes, variable bindings or
 * matrix dependencies. Input length, nesting and token count are bounded; failures release temporary values.
 */
#include <ctype.h>
#include <string.h>

#include "computation-t.h"
#define MARS_CALC_INTERNAL_ACCESS
#include "calc_internal.h"
#define MARS_SHARED_CALC_INTERNAL_ACCESS
#include "calc_constants_internal.h"
#define MARS_SHARED_CALC_INTERNAL_ACCESS
#include "calc_replay_internal.h"

enum { CALC_TOKEN_NUMBER = 256, CALC_TOKEN_NAME, CALC_TOKEN_BAD, CALC_TOKEN_FRACTION, CALC_TOKEN_FRACTION_LITERAL };

typedef struct {
    const char *input, *cursor, *start, *error;
    size_t length;
    unsigned tokens, depth;
    int token;
    bool integer;
    number_t previous;
    calc_replay_t *replay;
    size_t previous_position;
    calc_angle_mode_t angles;
} calc_parser_t;

static size_t calc_fraction_glyph_bytes(const unsigned char *p)
{
    /* The supported single-glyph fractions occupy two contiguous Unicode blocks. */
    if (p[0] == 0xc2 && p[1] >= 0xbc && p[1] <= 0xbe)
        return 2;
    return p[0] == 0xe2 && p[1] == 0x85 && p[2] >= 0x90 && p[2] <= 0x9e ? 3 : 0;
}

static size_t calc_fraction_digit_bytes(const unsigned char *p, bool numerator)
{
    if (!numerator)
        return p[0] == 0xe2 && p[1] == 0x82 && p[2] >= 0x80 && p[2] <= 0x89 ? 3 : 0;
    if (p[0] == 0xc2 && (p[1] == 0xb9 || p[1] == 0xb2 || p[1] == 0xb3))
        return 2;
    return p[0] == 0xe2 && p[1] == 0x81 && (p[2] == 0xb0 || (p[2] >= 0xb4 && p[2] <= 0xb9)) ? 3 : 0;
}

static size_t calc_fraction_literal_bytes(const unsigned char *p)
{
    size_t glyph = calc_fraction_glyph_bytes(p);
    if (glyph)
        return glyph;
    const unsigned char *at = p;
    size_t bytes;
    while ((bytes = calc_fraction_digit_bytes(at, true)) != 0)
        at += bytes;
    if (at == p || strncmp((const char *)at, "⁄", 3))
        return 0;
    at += 3;
    const unsigned char *denominator = at;
    while ((bytes = calc_fraction_digit_bytes(at, false)) != 0)
        at += bytes;
    return at == denominator ? 0 : (size_t)(at - p);
}

static void calc_lex(calc_parser_t *parser)
{
    while (isspace((unsigned char)*parser->cursor))
        ++parser->cursor;
    parser->start = parser->cursor;
    parser->length = 1;
    parser->integer = false;
    computation_t *control = computation_current();
    if (++parser->tokens > 8192 || (control && !computation_checkpoint(control, 1))) {
        parser->error = "Calculation stopped or input contains too many operations";
        parser->token = CALC_TOKEN_BAD;
        return;
    }
    unsigned char first = (unsigned char)*parser->cursor;
    parser->token = first;
    if (!first)
        return;
    if (isdigit(first) || first == '.') {
        bool digit = false;
        while (isdigit((unsigned char)*parser->cursor)) {
            digit = true;
            ++parser->cursor;
        }
        parser->integer = digit;
        if (*parser->cursor == '.') {
            parser->integer = false;
            ++parser->cursor;
            while (isdigit((unsigned char)*parser->cursor)) {
                digit = true;
                ++parser->cursor;
            }
        }
        if (*parser->cursor == 'e' || *parser->cursor == 'E') {
            const char *exponent = parser->cursor + 1;
            if (*exponent == '+' || *exponent == '-')
                ++exponent;
            if (isdigit((unsigned char)*exponent)) {
                parser->integer = false;
                parser->cursor = exponent;
                while (isdigit((unsigned char)*parser->cursor))
                    ++parser->cursor;
            }
        }
        parser->token = digit ? CALC_TOKEN_NUMBER : CALC_TOKEN_BAD;
    } else if (isalpha(first) || first == '_' || first == '@' || first >= 128) {
        size_t fraction = calc_fraction_literal_bytes((const unsigned char *)parser->cursor);
        if (fraction) {
            parser->token = CALC_TOKEN_FRACTION_LITERAL;
            parser->cursor += fraction;
        } else if (!strncmp(parser->cursor, "⁄", 3)) {
            parser->token = CALC_TOKEN_FRACTION;
            parser->cursor += 3;
        } else if (!strncmp(parser->cursor, "×", 2) || !strncmp(parser->cursor, "÷", 2) ||
            !strncmp(parser->cursor, "−", 3)) {
            parser->token = !strncmp(parser->cursor, "×", 2) ? '*' :
                            !strncmp(parser->cursor, "÷", 2) ? '/' : '-';
            parser->cursor += parser->token == '-' ? 3 : 2;
        } else if (!strncmp(parser->cursor, "π", 2)) {
            parser->cursor += 2;
            parser->token = CALC_TOKEN_NAME;
        } else {
            const char *fraction_start = NULL;
            do {
                ++parser->cursor;
                first = (unsigned char)*parser->cursor;
                if (!fraction_start && (calc_fraction_glyph_bytes((const unsigned char *)parser->cursor) ||
                    calc_fraction_digit_bytes((const unsigned char *)parser->cursor, true) ||
                    !strncmp(parser->cursor, "⁄", 3)))
                    fraction_start = parser->cursor;
            } while (isalnum(first) || first == '_' || first >= 128);
            if (fraction_start) {
                /* A registered function owns its superscripts; otherwise retain implicit fraction multiplication. */
                size_t length = (size_t)(parser->cursor - parser->start);
                char name[64];
                bool known = length < sizeof name;
                if (known) {
                    memcpy(name, parser->start, length);
                    name[length] = 0;
                    known = calc_operation_find(name) != NULL;
                }
                if (!known) parser->cursor = fraction_start;
            }
            parser->token = CALC_TOKEN_NAME;
        }
    } else {
        ++parser->cursor;
    }
    parser->length = (size_t)(parser->cursor - parser->start);
}

typedef struct {
    number_t value;
    size_t position;
} calc_term_t;

static calc_term_t calc_parse_expression(calc_parser_t *parser, unsigned minimum);

static calc_term_t calc_term_record(calc_parser_t *parser, number_t value, size_t position)
{
    if (parser->replay && !position && !parser->error) {
        parser->error = "Replay list exceeds its resource limit or cannot allocate an instruction";
        num_destroy(&value);
        value = NUM_NAN;
    }
    return (calc_term_t){value, position};
}

static calc_term_t calc_term_call(calc_parser_t *parser, const calc_operation_t *operation,
                                 const calc_term_t *terms, unsigned count)
{
    number_t arguments[CALC_STACK_LIMIT];
    size_t positions[CALC_STACK_LIMIT];
    for (unsigned i = 0; i < count; ++i) {
        arguments[i] = terms[i].value;
        positions[i] = terms[i].position;
    }
    number_t value = parser->error ? NUM_NAN :
        calc_operation_run(operation, arguments, count, parser->angles);
    size_t position = parser->replay && !parser->error ?
        calc_replay_call(parser->replay, operation, positions, count, parser->angles, value) : 0;
    return calc_term_record(parser, value, position);
}

static calc_term_t calc_parse_name(calc_parser_t *parser)
{
    char name[64];
    if (parser->length >= sizeof name) {
        parser->error = "Function name is too long";
        return (calc_term_t){NUM_NAN, 0};
    }
    memcpy(name, parser->start, parser->length);
    name[parser->length] = 0;
    /* Preserve canonical mixed-case names before trying the existing lowercase spellings. */
    const calc_operation_t *operation = calc_operation_find(name);
    for (size_t i = 0; i < parser->length; ++i)
        name[i] = (char)tolower((unsigned char)name[i]);
    calc_lex(parser);
    if (!strcmp(name, "ans")) {
        if (!num_is_finite(parser->previous))
            parser->error = "There is no previous answer";
        size_t position = parser->previous_position;
        if (parser->replay && !position && num_is_finite(parser->previous))
            position = calc_replay_frozen(parser->replay, parser->previous);
        return calc_term_record(parser, calc_value_clone(parser->previous), position);
    }
    number_t constant = NUM_NAN;
    if (!operation)
        operation = calc_operation_find(name);
    if ((!operation || parser->token != '(') &&
        calc_constant_value(name, (unsigned)num_get_default_prec_bits(), &constant)) {
        const char *identity = name;
        number_t native = NUM_NAN;
        if (num_constant_value(name, &native)) {
            const char *canonical = num_constant_name(native);
            if (canonical)
                identity = canonical;
        }
        size_t position = parser->replay ? calc_replay_source(parser->replay, identity, true) : 0;
        num_destroy(&native);
        return calc_term_record(parser, constant, position);
    }
    if (!operation || parser->token != '(') {
        parser->error = "Unknown name or missing function parentheses";
        return (calc_term_t){NUM_NAN, 0};
    }
    calc_lex(parser);
    calc_term_t arguments[CALC_STACK_LIMIT];
    unsigned count = 0;
    while (!parser->error && parser->token != ')') {
        if (count == CALC_STACK_LIMIT) {
            parser->error = "Functions accept at most 64 numerical arguments";
            break;
        }
        arguments[count++] = calc_parse_expression(parser, 0);
        if (parser->token != ',')
            break;
        calc_lex(parser);
        if (parser->token == ')')
            parser->error = "Missing function argument";
    }
    calc_term_t result = {NUM_NAN, 0};
    if (!parser->error && parser->token == ')' && count >= operation->info.minimum_arity &&
        count <= operation->info.maximum_arity) {
        calc_lex(parser);
        result = calc_term_call(parser, operation, arguments, count);
    } else if (!parser->error) {
        parser->error = "Missing closing parenthesis or wrong function argument count";
    }
    for (unsigned i = 0; i < count; ++i)
        num_destroy(&arguments[i].value);
    return result;
}

static calc_term_t calc_parse_primary(calc_parser_t *parser)
{
    if (parser->token == CALC_TOKEN_NUMBER || parser->token == CALC_TOKEN_FRACTION_LITERAL) {
        bool number = parser->token == CALC_TOKEN_NUMBER, integer = parser->integer;
        string_t *literal = string_new();
        bool ok = literal && string_append_bytes(literal, parser->start, parser->length) >= 0;
        number_t value = ok ? calc_value_bound(num_create_from_text(literal), (unsigned)num_get_default_prec_bits()) :
                             NUM_NAN;
        size_t position = ok && parser->replay ? calc_replay_source(parser->replay, string_c_str(literal), false) : 0;
        calc_term_t result = calc_term_record(parser, value, position);
        string_free(literal);
        calc_lex(parser);
        if (number && parser->token == CALC_TOKEN_FRACTION_LITERAL) {
            calc_term_t fraction = calc_parse_primary(parser);
            if (!integer || !num_ge(fraction.value, NUM_ZERO) || !num_lt(fraction.value, NUM_ONE)) {
                parser->error = "A mixed number needs a whole part followed by a proper fraction";
                num_destroy(&result.value);
                result = (calc_term_t){NUM_NAN, 0};
            } else {
                calc_term_t operands[2] = {result, fraction};
                calc_term_t mixed = calc_term_call(parser, calc_operation_find("+"), operands, 2);
                num_destroy(&result.value);
                result = mixed;
            }
            num_destroy(&fraction.value);
        }
        return result;
    }
    if (parser->token == CALC_TOKEN_NAME)
        return calc_parse_name(parser);
    if (parser->token == '+' || parser->token == '-') {
        bool negative = parser->token == '-';
        calc_lex(parser);
        calc_term_t operand = calc_parse_expression(parser, 25);
        calc_term_t result = negative ? calc_term_call(parser, calc_operation_find("neg"), &operand, 1) :
                                       (calc_term_t){num_clone(operand.value), operand.position};
        num_destroy(&operand.value);
        return result;
    }
    if (parser->token == '(') {
        calc_lex(parser);
        calc_term_t result = calc_parse_expression(parser, 0);
        if (parser->token != ')')
            parser->error = "Missing closing parenthesis";
        else
            calc_lex(parser);
        return result;
    }
    parser->error = "Expected a number, constant or function";
    return (calc_term_t){NUM_NAN, 0};
}

static calc_term_t calc_parse_expression(calc_parser_t *parser, unsigned minimum)
{
    if (parser->error)
        return (calc_term_t){NUM_NAN, 0};
    if (++parser->depth > 128) {
        parser->error = "Expression nesting exceeds 128 levels";
        --parser->depth;
        return (calc_term_t){NUM_NAN, 0};
    }
    calc_term_t left = calc_parse_primary(parser);
    while (!parser->error && num_is_finite(left.value)) {
        if ((parser->token == '%' || parser->token == '!') && minimum <= 40) {
            const char *operation = parser->token == '%' ? "%" : "factorial";
            calc_lex(parser);
            calc_term_t next = calc_term_call(parser, calc_operation_find(operation), &left, 1);
            num_destroy(&left.value);
            left = next;
            continue;
        }
        bool implicit = parser->token == '(' || parser->token == CALC_TOKEN_NAME ||
                        parser->token == CALC_TOKEN_FRACTION_LITERAL;
        int token = implicit ? '*' : parser->token;
        unsigned binding = token == '+' || token == '-' ? 10 : token == '*' || token == '/' ? 20 :
                           token == '^' ? 30 : token == CALC_TOKEN_FRACTION ? 45 : 0;
        if (!binding || binding < minimum)
            break;
        if (!implicit)
            calc_lex(parser);
        calc_term_t right = calc_parse_expression(parser, binding + (token != '^'));
        char name[2] = {token == CALC_TOKEN_FRACTION ? '/' : (char)token, 0};
        calc_term_t arguments[2] = {left, right};
        calc_term_t next = calc_term_call(parser, calc_operation_find(name), arguments, 2);
        num_destroy(&left.value);
        num_destroy(&right.value);
        left = next;
    }
    --parser->depth;
    return left;
}

/* Evaluate native numeric input without constructing a symbolic expression tree. */
number_t calc_parse(const char *input, number_t previous, const char **error, calc_angle_mode_t angles)
{
    return calc_parse_record(input, previous, error, angles, NULL, 0, NULL);
}

/* Record original literals and resolved numerical calls alongside the ordinary parser's owning result. */
number_t calc_parse_record(const char *input, number_t previous, const char **error, calc_angle_mode_t angles,
                           calc_replay_t *replay, size_t previous_position, size_t *position)
{
    *error = NULL;
    if (position)
        *position = 0;
    if (!input || strnlen(input, CALC_INPUT_LIMIT + 1) > CALC_INPUT_LIMIT) {
        *error = "Input exceeds 262144 bytes";
        return NUM_NAN;
    }
    size_t start = calc_replay_count(replay);
    calc_parser_t parser = {.input = input, .cursor = input, .previous = previous, .angles = angles,
                            .replay = replay, .previous_position = previous_position};
    calc_lex(&parser);
    calc_term_t result = calc_parse_expression(&parser, 0);
    if (!parser.error && !num_is_finite(result.value))
        parser.error = "Operation has no finite result, exceeds its work limit or was cancelled";
    if (!parser.error && parser.token)
        parser.error = "Unexpected trailing input";
    *error = parser.error;
    if (parser.error) {
        num_destroy(&result.value);
        calc_replay_truncate(replay, start);
        return NUM_NAN;
    }
    if (position)
        *position = result.position;
    return result.value;
}
