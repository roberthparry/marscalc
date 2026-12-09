/**
 * @file format_mask_internal.h
 * @brief Private spreadsheet cell format mask compiler and rendering contracts.
 *
 * Shares immutable section and token metadata between the format module's number and calendar renderers,
 * with allocation-free colour resolution for the custom-code compiler.
 * Type-owning adapters use the public coefficient and civil-component APIs in format-t.h or the controlled
 * exact-rational facade in src/internal/format_rational_internal.h instead.
 */
#ifndef MARS_FORMAT_MASK_INTERNAL_H
#define MARS_FORMAT_MASK_INTERNAL_H
#if !defined(MARS_FORMAT_INTERNAL_ACCESS) && \
    (!defined(__INTELLISENSE__) || !defined(__INCLUDE_LEVEL__) || __INCLUDE_LEVEL__ > 0)
#error "Private header requires MARS_FORMAT_INTERNAL_ACCESS."
#endif

#include <gmp.h>

#include "format-t.h"

/**
 * @brief Resolve an opaque named colour using the generated minimal perfect-hash dictionary.
 * @param text Borrowed ASCII name span, compared case-insensitively; need not be NUL-terminated.
 * @param length Exact byte count of the name.
 * @param[out] rgb Required destination for the 24-bit RGB value on success; unchanged for an unknown name.
 * @param[out] ansi Required destination for a legacy terminal SGR code or zero; unchanged for an unknown name.
 * @return True for a supported name, false otherwise. Allocates nothing, retains no inputs, transfers no ownership
 * and is reentrant. All dictionary data is private to its generated C translation unit.
 */
bool fmt_mask_colour_named(const char *text, size_t length, unsigned *rgb, unsigned *ansi);

/** @brief Compiled text effects; script effects select Unicode substitutions rather than terminal controls. */
typedef enum {
    FMT_STYLE_BOLD = 1u, /**< Request ANSI bold text. */
    FMT_STYLE_DIM = 2u, /**< Request ANSI dim text. */
    FMT_STYLE_ITALIC = 4u, /**< Request ANSI italic text. */
    FMT_STYLE_UNDERLINE = 8u, /**< Request ANSI underlined text. */
    FMT_STYLE_STRIKE = 16u, /**< Request ANSI strikethrough text. */
    FMT_STYLE_SUPERSCRIPT = 32u, /**< Substitute supported Unicode superscript characters. */
    FMT_STYLE_SUBSCRIPT = 64u, /**< Substitute supported Unicode subscript characters. */
} fmt_style_t;

/** @brief Text decoration accumulated while compiling one independently styled mask section. */
typedef struct {
    unsigned styles; /**< Private text-effect bits; repeated effects are idempotent. */
    unsigned rgb; /**< Fixed 24-bit colour when has_colour is true and ansi is zero. */
    unsigned ansi; /**< Terminal-theme foreground code, or zero for fixed RGB. */
    bool has_colour; /**< A named colour or numbered palette entry was selected. */
} fmt_mask_decoration_t;

/**
 * @brief Accumulate text effects and an optional colour, compiling the ANSI portion into one SGR prefix.
 * @param[out] prefix Borrowed output buffer receiving a NUL-terminated prefix on success.
 * @param capacity Available output bytes, including the terminating NUL; section buffers provide 48 bytes.
 * @param[in,out] decoration Required section state; effects accumulate and a later colour replaces the earlier colour.
 * @param text Borrowed space-separated style words followed by an optional colour, without brackets or a required NUL.
 * @param length Exact byte length of the directive.
 * @return True for a recognised non-empty directive whose prefix fits; false for an unknown word, invalid palette
 * index or insufficient capacity, leaving both destinations unchanged. Allocates nothing, retains no inputs and
 * transfers no ownership. Reentrant; style and colour names use checked minimal perfect hashes during compilation.
 */
bool fmt_mask_colour(char *prefix, size_t capacity, fmt_mask_decoration_t *decoration,
                     const char *text, size_t length);

/**
 * @brief Substitute supported ASCII characters with Unicode subscript or superscript forms in owned text.
 * @param text Owned UTF-8 text, consumed even on failure; NULL is accepted and returned unchanged.
 * @param styles Compiled effect bits; only FMT_STYLE_SUPERSCRIPT and FMT_STYLE_SUBSCRIPT are inspected.
 * @param prefix Borrowed NUL-terminated ANSI prefix, possibly empty; applied with its reset in the same output pass.
 * @return Owned result released with string_free(), or NULL on allocation failure. Returns the original string
 * without allocation when neither substitution nor an ANSI prefix is needed. Preserves other characters and controls;
 * has no locale, terminal or external-data dependency. Reentrant and retains no borrowed storage.
 */
string_t *fmt_mask_script(string_t *text, unsigned styles, const char *prefix);

/**
 * @brief Apply compiled Unicode effects and an ANSI prefix to owned rendered text.
 * @param text Owned core text, consumed even on failure; NULL is accepted.
 * @param decoration Borrowed compiled effects, retained only during the call.
 * @param prefix Borrowed NUL-terminated ANSI prefix, possibly empty.
 * @return Owned decorated text released with string_free(), or NULL on allocation failure. Unchanged text is reused.
 */
string_t *fmt_colour_apply(string_t *text, const fmt_mask_decoration_t *decoration, const char *prefix);

/** @brief Token kinds; compiler dispatch translates source characters into this closed vocabulary. */
typedef enum {
    FX_LITERAL,        /**< Exact UTF-8 source span. */
    FX_DIGIT,          /**< Mandatory, optional or space-reserving numeric placeholder. */
    FX_DOT,            /**< Decimal or fractional-second separator. */
    FX_COMMA,          /**< Grouping or scaling directive. */
    FX_PERCENT,        /**< Percentage scaling and visible percent sign. */
    FX_EXPONENT,       /**< Scientific exponent marker and sign policy. */
    FX_SLASH,          /**< Fraction separator. */
    FX_TEXT,           /**< Borrowed text insertion. */
    FX_GENERAL,        /**< General numerical presentation. */
    FX_SPACE,          /**< Reserve one visible character. */
    FX_FILL,           /**< Repeat a visible character to the supplied field width. */
    FX_YEAR,           /**< Gregorian year field. */
    FX_MONTH,          /**< Gregorian month number or English name. */
    FX_DAY,            /**< Day number or English weekday name. */
    FX_WEEKDAY_SHORT,  /**< English weekday abbreviation limited to one, two or three letters. */
    FX_DAY_ORDINAL,    /**< English ordinal day, optionally with a superscript suffix. */
    FX_HOUR,           /**< Hour within a day or twelve-hour period. */
    FX_MINUTE,         /**< Contextually resolved minute within an hour. */
    FX_SECOND,         /**< Second within a minute. */
    FX_AMPM,           /**< Twelve-hour period marker. */
    FX_ELAPSED_HOUR,   /**< Total elapsed hours without wrapping. */
    FX_ELAPSED_MINUTE, /**< Total elapsed minutes without wrapping. */
    FX_ELAPSED_SECOND, /**< Total elapsed seconds without wrapping. */
    FX_LONG_DATE,      /**< MARS long Gregorian date convention. */
    FX_LONG_TIME,      /**< MARS long 24-hour time convention. */
    FX_SUBSECOND,      /**< Resolved decimal separator and following fractional-second placeholders. */
    FX_INTEGER_DIGIT,  /**< Resolved decimal/scientific integer placeholder. */
    FX_FRACTION_DIGIT, /**< Resolved decimal/scientific fractional placeholder. */
    FX_KIND_COUNT      /**< Token-table size; never emitted by the compiler. */
} fmt_mask_kind_t;

/** @brief Presentation properties resolved by the lexer rather than re-read from source during rendering. */
typedef enum {
    FX_REQUIRED = 1u,         /**< A zero placeholder must display a digit. */
    FX_RESERVED = 2u,         /**< A question-mark placeholder reserves a space when omitted. */
    FX_UPPER_PERIOD = 4u,     /**< Emit upper-case AM/PM text. */
    FX_SUPERSCRIPT = 8u,      /**< Raise the ordinal suffix. */
    FX_POSITIVE_EXPONENT = 16u, /**< Include an explicit positive exponent sign. */
    FX_DATE_CONTEXT = 32u,    /**< Participates in contextual neighbouring date-field lookup. */
    FX_HOUR_CONTEXT = 64u,    /**< An hour field makes a following short month field denote minutes. */
    FX_SECOND_CONTEXT = 128u, /**< A second field makes a preceding short month field denote minutes. */
    FX_UPPER_NAME = 256u,     /**< Upper-case English calendar names and ordinary ordinal suffixes. */
    FX_LOWER_NAME = 512u,     /**< Lower-case English calendar names and ordinary ordinal suffixes. */
    FX_UNQUOTED_SPACE = 1024u /**< Literal ASCII space eligible for integer grouping during compilation. */
} fmt_mask_flags_t;

/** @brief Source of a compact numeric placeholder run's repetition count. */
typedef enum {
    FX_REPEAT_FIXED, /**< Literal repetition count, normally one. */
    FX_REPEAT_BINDING, /**< Named integral binding resolved to an argument index during compilation. */
    FX_REPEAT_GLOBAL /**< Remaining global significant-digit budget of an optional fractional run. */
} fmt_mask_repeat_t;

/** @brief One source span with a resolved presentation role. */
typedef struct {
    fmt_mask_kind_t kind; /**< Direct rendering category. */
    size_t start; /**< Byte offset into the owned code. */
    size_t length; /**< Byte count, repeated date-letter count, or explicit weekday abbreviation limit. */
    size_t next; /**< Next token index after any compile-time fusion of placeholder runs. */
    unsigned flags; /**< Resolved fmt_mask_flags_t properties. */
    fmt_mask_repeat_t repeat_kind; /**< Literal, named or global repetition source. */
    size_t repeat; /**< Literal count or compiled argument index for a named count. */
    size_t repeat_name; /**< Byte offset of a named count in the owned code. */
    size_t repeat_name_length; /**< Named count byte length; zero for a literal or wildcard. */
    unsigned repeat_type; /**< Compiled integral argument category for a named count. */
    bool counted; /**< Explicit parentheses were supplied after this numeric placeholder. */
} fmt_mask_token_t;

/** @brief One of at most four independently selected spreadsheet cell format mask sections. */
typedef struct {
    size_t first; /**< First token index. */
    size_t count; /**< Number of tokens. */
    int condition; /**< Zero or comparison code: 1 <, 2 <=, 3 =, 4 <>, 5 >=, 6 >. */
    char *threshold; /**< Owned unsigned normalised comparison digits, or NULL. */
    int threshold_point; /**< Decimal point position of the comparison value. */
    bool threshold_negative; /**< Comparison value sign. */
    fmt_mask_decoration_t decoration; /**< Accumulated compile-time text effects and foreground selection. */
    char colour[48]; /**< Optional compiled ANSI colour and text-effect prefix, including its terminating NUL. */
    bool date; /**< Contains calendar or elapsed-time fields. */
    bool ampm; /**< Uses twelve-hour time. */
    bool general; /**< Contains the General keyword. */
    bool text; /**< Contains a text insertion placeholder. */
    bool grouping; /**< Contains a grouping comma before the last integer placeholder. */
    char group_separator; /**< Repeated grouping separator: comma or ASCII space. */
    bool counted; /**< Contains compact numeric placeholder runs. */
    bool global_fraction; /**< Contains a final optional fractional run using the global precision budget. */
    bool has_seconds; /**< Contains seconds; omitted seconds must not round another date or time field. */
    bool name_case_set; /**< A native calendar-name case directive was encountered during compilation. */
    unsigned name_case; /**< Current compile-time name case, copied into subsequent tokens. */
    int shift; /**< Decimal scaling from percent and trailing commas. */
    size_t decimal; /**< Decimal token index, or SIZE_MAX. */
    size_t exponent; /**< Scientific exponent token index, or SIZE_MAX. */
    size_t slash; /**< Fraction slash token index, or SIZE_MAX. */
    size_t first_digit; /**< First numeric placeholder index, or SIZE_MAX. */
    size_t last_digit; /**< Last numeric placeholder index, or SIZE_MAX. */
    unsigned whole; /**< Count of integer placeholders. */
    unsigned fractional; /**< Count of decimal places. */
    unsigned minimum_fraction; /**< Position after the last mandatory fractional placeholder. */
    unsigned exponent_digits; /**< Mandatory exponent digit count, resolved once during compilation. */
    unsigned second_precision; /**< Maximum fractional-second precision, resolved once during compilation. */
} fmt_mask_section_t;

/** @brief Immutable spreadsheet cell format mask custom code; template ownership includes all tokens and comparison values. */
struct _fmt_mask_t {
    char *code; /**< Owned exact UTF-8 code. */
    size_t length; /**< Owned code's byte length, captured once. */
    fmt_mask_token_t *tokens; /**< Owned contiguous token array. */
    size_t count; /**< Initialised token count. */
    unsigned sections; /**< Section count from one through four. */
    bool spreadsheet_mode; /**< Explicit mask: mode retains case-insensitive, contextual month/minute rules. */
    bool global_precision; /**< A section contains a global-precision wildcard run. */
    bool counted; /**< A section contains compact placeholder runs. */
    bool numeric_style; /**< Named percent/currency presentation; preserves a negative zero's sign. */
    const char *local_decimal; /**< Static jurisdiction decimal separator, or NULL for ordinary masks. */
    const char *local_group; /**< Static jurisdiction grouping separator, or NULL for ordinary masks. */
    unsigned primary_group; /**< Local rightmost grouping width, or zero for ordinary three-digit grouping. */
    unsigned secondary_group; /**< Local repeated grouping width to the left of the first group. */
    fmt_mask_section_t section[4]; /**< Directly indexed section metadata. */
};

/** @brief Render-local argument array; compiled masks retain none of these values or pointers. */
struct _fmt_mask_context_t {
    const fmt_arg_t *arguments; /**< Borrowed current bindings, valid throughout the call. */
    size_t count; /**< Number of current bindings. */
    size_t precision; /**< Global significant-digit budget captured for this field. */
};

/**
 * @brief Resolve a compact run without parsing its source name again.
 * @param options Borrowed field options and optional call-local bindings.
 * @param token Borrowed compiled numeric token.
 * @param point Mantissa decimal point after scaling and scientific normalisation.
 * @param preceding Number of fractional positions before this run.
 * @param[out] count Required destination for a repetition count from zero through 10000.
 * @param[out] error Optional diagnostic destination.
 * @return True on success; false for a changed binding, invalid count or unsupported range. Retains nothing.
 */
bool fmt_mask_repeat(const fmt_options_t *options, const fmt_mask_token_t *token, int point,
                     size_t preceding, size_t *count, fmt_error_t *error);

/**
 * @brief Resolve integer, fractional and exponent run totals for one render.
 * @param options Borrowed field options and call-local bindings.
 * @param section Borrowed compiled numeric section.
 * @param point Mantissa decimal point after scaling and scientific normalisation.
 * @param[out] resolved Required destination for a shallow section copy with current counts.
 * @param[out] error Optional diagnostic destination.
 * @return True on success; false on invalid counts or a total exceeding 10000 positions. Retains nothing.
 */
bool fmt_mask_counts(const fmt_options_t *options, const fmt_mask_section_t *section, int point,
                     fmt_mask_section_t *resolved, fmt_error_t *error);

/**
 * @brief Check every section's current run counts before a backend consumes the mask.
 * @param options Borrowed compiled mask and current call-local bindings.
 * @param[out] error Optional diagnostic destination.
 * @return True for valid counts, false with a published type, missing-binding or range diagnostic.
 * @note Retains nothing and ensures that numeric backends report the same errors for unused section counts.
 */
bool fmt_mask_check_counts(const fmt_options_t *options, fmt_error_t *error);

/** @brief Call-local position of a repeat-fill field, measured before terminal colour is added. */
typedef struct {
    const fmt_mask_token_t *token; /**< Borrowed repeat character, or NULL when absent. */
    size_t offset; /**< Byte insertion position within the uncoloured output. */
} fmt_mask_fill_t;

/**
 * @brief Convert an unsigned decimal coefficient to a canonical exact rational.
 * @param[out] value Initialised GMP rational, replaced on success.
 * @param digits Validated non-empty unsigned decimal coefficient.
 * @param point Decimal point position relative to its first digit.
 * @return Nothing. Borrows the coefficient, retains nothing and uses local GMP scratch; reentrant.
 */
void fmt_mask_decimal_ratio(mpq_ptr value, const char *digits, int point);

/**
 * @brief Render coefficient-based sections, optionally preserving an exact rational input.
 * @param options Borrowed compiled mask options.
 * @param digits Borrowed validated unsigned decimal coefficient, used for decimal and calendar sections.
 * @param point Decimal point position relative to the first digit.
 * @param negative Sign bit, including signed zero.
 * @param exact Optional borrowed canonical rational used for conditions and fraction sections; never changed.
 * @param[out] error Optional diagnostic destination.
 * @return Owned string released with string_free(), or NULL on invalid input, range or allocation failure.
 * Scratch is local, no arguments are retained and independent calls are reentrant.
 */
string_t *fmt_mask_decimal_value(const fmt_options_t *options, const char *digits, int point, bool negative,
                                mpq_srcptr exact, fmt_error_t *error);

/**
 * @brief Compare an exact rational with a compiled section's decimal threshold.
 * @param value Borrowed canonical rational; not modified.
 * @param section Borrowed section with a valid threshold coefficient and sign.
 * @return Negative, zero or positive according to value versus threshold. Local scratch is released; reentrant.
 */
int fmt_mask_ratio_compare(mpq_srcptr value, const fmt_mask_section_t *section);

/**
 * @brief Append a fraction using exact continued fractions and arbitrary-sized integers.
 * @param out Borrowed output builder, appended to on success; caller releases it even on failure.
 * @param plan Borrowed compiled mask, valid during the call.
 * @param section Borrowed selected fraction section of plan.
 * @param value Borrowed canonical magnitude; sign is handled by the caller, scaling by this function.
 * @param[out] error Optional diagnostic destination.
 * @param[in,out] fill Borrowed fill metadata updated for repeat-fill tokens.
 * @return True on success; false with a diagnostic on invalid fraction fields or allocation failure.
 * Scratch is local, no inputs are retained and independent calls are reentrant.
 */
bool fmt_mask_fraction(string_t *out, const fmt_mask_t *plan, const fmt_mask_section_t *section,
                       mpq_srcptr value, fmt_error_t *error, fmt_mask_fill_t *fill);

/**
 * @brief Check that an exact decimal interval gives identical fraction output in one section.
 * @param plan Borrowed compiled mask.
 * @param section Borrowed fraction section of plan.
 * @param first_digits Borrowed validated unsigned coefficient for one endpoint.
 * @param first_point Decimal point position of that endpoint.
 * @param last_digits Borrowed validated unsigned coefficient for the other endpoint.
 * @param last_point Decimal point position of the other endpoint.
 * @return True for matching fraction output; false for a boundary or failure. Local scratch and output are
 * released before returning; retains no inputs and is reentrant. Sign stability is checked by the caller.
 */
bool fmt_mask_fraction_stable(const fmt_mask_t *plan, const fmt_mask_section_t *section,
                              const char *first_digits, int first_point, const char *last_digits, int last_point);

/**
 * @brief Distinguish spreadsheet cell format mask codes from ordinary native presentation names.
 * @param code Borrowed UTF-8 presentation span; need not be NUL-terminated.
 * @param length Exact byte count of the presentation span.
 * @return True for a custom-code spelling; false for ordinary presentation. Retains nothing and cannot fail.
 */
bool fmt_mask_detect(const char *code, size_t length);

/**
 * @brief Fold one ASCII byte without consulting the process locale.
 * @param byte Input byte; non-ASCII bytes are unchanged.
 * @return Lower-case ASCII byte or the original byte. Allocates nothing and cannot fail.
 */
static inline unsigned char fmt_mask_lower(unsigned char byte) {
    return byte >= 'A' && byte <= 'Z' ? (unsigned char)(byte + ('a' - 'A')) : byte;
}

/**
 * @brief Compare ASCII text case-insensitively within a bounded prefix.
 * @param a Borrowed text with length readable bytes or an earlier NUL terminator.
 * @param b Borrowed text with the same readable-byte contract.
 * @param length Maximum byte count to compare.
 * @return Zero for an equal prefix, otherwise a signed byte difference. Retains nothing and is reentrant.
 */
int fmt_mask_ascii_compare(const char *a, const char *b, size_t length);

/**
 * @brief Tokenise the next section through directly indexed byte handlers.
 * @param[in,out] plan Owned-in-progress plan with enough token capacity for its source bytes.
 * @param[in,out] section Current section receiving tokens and presentation properties.
 * @param[in,out] position Required byte cursor, left at a semicolon or the terminating NUL on success.
 * @param[out] error Optional diagnostic destination.
 * @return True on success; false on syntax or allocation failure. Retains no extra resources beyond plan ownership.
 */
bool fmt_mask_lex_section(fmt_mask_t *plan, fmt_mask_section_t *section, size_t *position, fmt_error_t *error);

/**
 * @brief Read a coefficient digit with implicit zero extension.
 * @param digits Borrowed ASCII coefficient containing length readable digits.
 * @param length Coefficient digit count.
 * @param index Signed position relative to the coefficient's first digit.
 * @return The indexed digit, or ASCII zero outside the coefficient. No ownership transfers or failures occur.
 */
static inline char fmt_mask_digit_at(const char *digits, size_t length, int index) {
    return index >= 0 && (size_t)index < length ? digits[index] : '0';
}

/**
 * @brief Round a mutable coefficient to nearest with halves away from zero.
 * @param[in,out] digits Caller-owned NUL-terminated coefficient, modified in place.
 * @param[in,out] length Required coefficient length, updated after rounding.
 * @param[in,out] point Required decimal point position, adjusted for a carry.
 * @param keep Number of significant coefficient digits to retain; may be negative for a small fixed-point value.
 * @note Allocates nothing, retains no storage and cannot fail for a valid coefficient buffer.
 */
void fmt_mask_round(char *digits, size_t *length, int *point, int keep);

/**
 * @brief Append an unsigned decimal integer with a minimum digit width.
 * @param[in,out] out Borrowed output string.
 * @param value Integer to append.
 * @param minimum Minimum digit count; zero padding is emitted directly without expanding the integer scratch.
 * @return True on success, false on allocation failure. Retains no inputs and transfers no ownership.
 */
bool fmt_mask_append_unsigned(string_t *out, uint64_t value, size_t minimum);

/**
 * @brief Render fixed or scientific fields through the compiled token dispatch table.
 * @param[in,out] out Borrowed destination.
 * @param options Borrowed immutable plan and render-local run bindings.
 * @param section Borrowed resolved numeric section.
 * @param[in,out] digits Mutable coefficient scratch, rounded in place and never retained.
 * @param length Coefficient digit count.
 * @param point Decimal point position before section scaling.
 * @param[in,out] fill Required call-local repeat-fill position.
 * @param[out] error Optional diagnostic destination.
 * @return True on success, false on invalid counts, range or output allocation failure. Transfers no ownership.
 */
bool fmt_mask_fixed(string_t *out, const fmt_options_t *options, const fmt_mask_section_t *section,
                     char *digits, size_t length, int point, fmt_mask_fill_t *fill, fmt_error_t *error);

/**
 * @brief Compile a complete custom code and validate its bounded section grammar.
 * @param code Borrowed UTF-8 code, copied before return.
 * @param[out] error Optional diagnostic destination.
 * @return Owned plan released with fmt_mask_free(), or NULL on syntax, range or allocation failure. Reentrant.
 */
fmt_mask_t *fmt_mask_compile(const char *code, fmt_error_t *error);

/** @brief Release a compiled plan. @param plan Owned plan or NULL; invalid after return. */
void fmt_mask_free(fmt_mask_t *plan);

/**
 * @brief Select and render a text section without interpreting input text as a format.
 * @param options Borrowed field options with a spreadsheet cell format mask plan.
 * @param value Borrowed UTF-8 value.
 * @return Owned string released with string_free(), or NULL on allocation failure. No inputs are retained.
 */
string_t *fmt_mask_text(const fmt_options_t *options, const string_t *value);

/**
 * @brief Append one literal, percent, spacing or repeat-fill token to an output.
 * @param[in,out] out Borrowed destination.
 * @param plan Borrowed source plan.
 * @param token Borrowed resolved token.
 * @param[in,out] fill Required call-local repeat position, initially zero-initialised.
 * @return True on success, false on allocation failure. Repeat fill is resolved by the field-width renderer.
 */
bool fmt_mask_literal(string_t *out, const fmt_mask_t *plan, const fmt_mask_token_t *token, fmt_mask_fill_t *fill);

/**
 * @brief Resolve repeat fill and apply a selected section's colour to owned rendered text.
 * @param text Owned uncoloured text, consumed even on failure.
 * @param plan Borrowed source plan.
 * @param section Borrowed section with an optional ANSI prefix.
 * @param options Borrowed options supplying the available field width.
 * @param fill Call-local repeat position, or a zero-initialised record without repeat fill.
 * @return Owned coloured text released with string_free(), or NULL on allocation failure. Reentrant.
 */
string_t *fmt_mask_finish(string_t *text, const fmt_mask_t *plan, const fmt_mask_section_t *section,
                           const fmt_options_t *options, fmt_mask_fill_t fill);

/**
 * @brief Render a serial value as a calendar date or elapsed time using a spreadsheet cell format mask.
 * @param options Borrowed options with the compiled code and available field width.
 * @param section Borrowed selected section.
 * @param serial Finite serial day value, using the 1900 date system.
 * @param[out] error Optional diagnostic destination.
 * @return Owned uncoloured text released with string_free(), or NULL on range or allocation failure. Reentrant.
 */
string_t *fmt_mask_calendar(const fmt_options_t *options, const fmt_mask_section_t *section,
                            long double serial, fmt_error_t *error);

#endif
