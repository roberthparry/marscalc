/**
 * @file format-t.h
 * @brief Typed brace formatting, named interpolation, output templates and checked text scanning.
 *
 * Use this module to format C values and text with automatic, indexed or named fields.
 * FMT(value) captures a value's type and source name once; FMT(name, value) supplies an explicit label.
 * fmt_named() accepts a binding name supplied as a C string at runtime.
 * Formatting creates string_t output, appends to strings or builders, or writes to FILE streams.
 * fmt_scan() reads complete structured text through named or positional SCAN() destinations. Integer ranges,
 * character-array capacities and complete matches are checked before any destination is changed.
 * Compiled templates own their text and binding layout and use direct argument indices during rendering.
 *
 * Argument descriptors borrow strings, views, runes and custom objects. They never acquire or release
 * those resources; keep the referenced values alive and unchanged during a call. Primitive scalars and adapter
 * payloads are copied into fixed-size storage. Release output with string_free() and templates with fmt_free().
 * Templates are immutable and shareable between threads using independent arguments and reentrant custom
 * callbacks. Diagnostics are thread-local. Module-owned adapters provide additional types without coupling this engine
 * to their representations. Each participating type header enables its own FMT() selection without an aggregate
 * integration header.
 * Adapters may compile immutable type-owned presentation plans and choose native lexical rules. These plans
 * belong to their template and are released with it; rendering does not repeatedly parse unit specifications.
 *
 * Spreadsheet cell format masks provide positive/negative/zero/text sections, conditions, terminal colours and text
 * effects (bold, dim, italic, underline, strikethrough, superscript and subscript), decimal,
 * scientific and fraction fields, and Gregorian date/time presentations. Codes are compiled once with the
 * enclosing template. English calendar names and explicit decimal/grouping conventions do not depend on the
 * host locale; literal mask tags retain their explicit currency symbols. Named percent and currency presentations
 * reuse the exact mask engine; jurisdiction currency metadata supplies offline monetary punctuation and placement.
 * The calculator's libmarscalc distribution retains numeric masks, percentages and colours but excludes
 * jurisdiction-backed currency presentations, which return FMT_ERROR_TYPE and require full libmars.
 * Numeric placeholders accept compact literal or named repetition counts; #(*) consumes the remaining global
 * significant-digit budget. Commas and unquoted spaces between integer placeholders repeat as grouping separators.
 * Fraction masks use exact integer continued fractions with up to 10000 denominator positions; exact rational
 * adapters preserve their operands without decimal conversion and all approximation errors are compared exactly.
 * Native date codes use M for months and m for minutes; an explicit mask: prefix selects contextual spreadsheet cell rules.
 * Leading colour brackets also decorate native and default presentations. Binding-aware adapters may colour
 * constant and variable bindings independently through compiled const/var overrides, without reparsing display text.
 */
#ifndef MARS_FORMAT_H
#define MARS_FORMAT_H

#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>
#include <stdio.h>

#include "string-t.h"

/** @brief Immutable compiled template; release its owned text and metadata with fmt_free(). */
typedef struct _fmt_t fmt_t;

/** @brief Formatting result category; detailed failures also identify a template byte offset and argument. */
typedef enum {
    FMT_OK,              /**< Operation succeeded. */
    FMT_ERROR_ARGUMENT,  /**< Required input or an argument value is invalid. */
    FMT_ERROR_MEMORY,    /**< Required output or metadata allocation failed. */
    FMT_ERROR_SYNTAX,    /**< Template syntax or encoding is invalid. */
    FMT_ERROR_MISSING,   /**< A referenced argument or binding does not exist. */
    FMT_ERROR_AMBIGUOUS, /**< A referenced name identifies more than one binding. */
    FMT_ERROR_TYPE,      /**< A presentation or compiled layout is incompatible with the supplied type. */
    FMT_ERROR_RANGE,     /**< An index, option or encoded output exceeds its supported range. */
    FMT_ERROR_IO         /**< A stream could not accept the complete output. */
} fmt_code_t;

/** @brief Non-owning diagnostic copied to callers or returned from thread-local storage. */
typedef struct {
    fmt_code_t code; /**< FMT_OK on success, otherwise the failure category. */
    size_t offset; /**< Zero-based template byte offset, or SIZE_MAX when unrelated to a template field. */
    size_t argument; /**< Zero-based argument index, or SIZE_MAX when no argument has been identified. */
    const char *message; /**< Static diagnostic text; never free or modify it. */
} fmt_error_t;

/** @brief Immutable compiled spreadsheet cell format mask, owned by its enclosing template. */
typedef struct _fmt_mask_t fmt_mask_t;

/** @brief Borrowed call-local mask bindings; interpreted only by the formatter's coefficient helpers. */
typedef struct _fmt_mask_context_t fmt_mask_context_t;

/** @brief Immutable compiled colour and binding-style overrides, borrowed from the enclosing template. */
typedef struct _fmt_colours_t fmt_colours_t;

/** @brief Type-independent display roles for native presentations and their bindings. */
typedef enum {
    FMT_COLOUR_VALUE, /**< The complete native presentation and default binding colour. */
    FMT_COLOUR_CONST, /**< An explicit constant-binding override. */
    FMT_COLOUR_VAR, /**< An explicit variable-binding override. */
    FMT_COLOUR_ROLE_COUNT /**< Role count; never passed as a renderable role. */
} fmt_colour_role_t;

/** @brief Parsed field options supplied to native and custom renderers; all pointers are borrowed. */
typedef struct {
    char alignment; /**< '<', '>', '^' or '=', or zero for the type's default alignment. */
    char fill; /**< Single ASCII padding character, normally a space. */
    char sign; /**< '+', space or '-' (the default); applies to numerical values. */
    bool alternate; /**< Request an alternate numeric representation, for example a base prefix. */
    bool zero; /**< Request sign-aware zero padding when no alignment is specified. */
    size_t width; /**< Minimum width in user-visible string characters, at most INT_MAX. */
    int precision; /**< Precision from zero through 10000, or -1 for the type's default. */
    const char *presentation; /**< NUL-terminated presentation name, or an empty string for the default. */
    const fmt_mask_t *mask; /**< Borrowed compiled spreadsheet cell format mask, or NULL for ordinary presentation. */
    const fmt_mask_context_t *mask_context; /**< Borrowed run counts and precision, valid only during rendering. */
    const fmt_colours_t *colours; /**< Borrowed colour prefixes for native presentations, or NULL. */
    const void *prepared; /**< Borrowed immutable module-owned presentation plan, or NULL; valid during rendering. */
} fmt_options_t;

/**
 * @brief Borrow the opening ANSI sequence for an explicitly styled binding role.
 * @param options Borrowed current field options, possibly NULL; not retained or modified.
 * @param role FMT_COLOUR_CONST or FMT_COLOUR_VAR; other values return NULL.
 * @return Borrowed prefix, or NULL when no override was supplied; never free it and use it only during rendering.
 * @note Prefixes already contain a reset and the selected colour/effects. No allocation, lookup or failure occurs.
 * A binding-aware adapter emits the prefix before the complete binding and fmt_colours_restore() afterwards.
 */
const char *fmt_colours_begin(const fmt_options_t *options, fmt_colour_role_t role);

/**
 * @brief Borrow the ANSI sequence restoring the containing field after a binding colour override.
 * @param options Borrowed current field options, possibly NULL; not retained or modified.
 * @return Borrowed reset/default-style sequence, or an empty string without a style plan; never free it.
 * The pointer remains valid only during rendering. Reentrant, allocates nothing and cannot fail.
 * @note Emit this only after a non-NULL fmt_colours_begin() result. The engine applies the outer default style.
 */
const char *fmt_colours_restore(const fmt_options_t *options);

/**
 * @brief Produce the unpadded core representation of a custom argument.
 * @param[in] value Borrowed caller-owned object, possibly NULL when the callback supports it.
 * @param[in] options Borrowed parsed options, valid only during the callback; implement supported presentation options.
 * @param[out] error Optional destination for failure details; set code and message when returning NULL.
 * @return Owned text released by the formatter with string_free(), or NULL on failure.
 * @note Do not retain options or acquire ownership of value. Callbacks used concurrently must be reentrant.
 * The engine applies alignment and padding to the returned core; the callback handles precision and numeric flags.
 */
typedef string_t *(*fmt_custom_fn)(const void *value, const fmt_options_t *options, fmt_error_t *error);

/** @brief Maximum copied adapter payload in bytes; capturing values never allocates additional storage. */
#define FMT_ADAPTER_CAPACITY 40u

/** @brief Module-owned field syntax selected before automatic mask recognition. */
typedef enum {
    FMT_SYNTAX_DEFAULT, /**< Use ordinary numeric/date mask detection and native options. */
    FMT_SYNTAX_OPTIONS, /**< Parse native options, then pass an opaque UTF-8 presentation to the adapter. */
    FMT_SYNTAX_RAW /**< Pass the whole presentation after colour and explicit alignment prefixes. */
} fmt_syntax_t;

/**
 * @brief Immutable module-owned formatting adapter and compiled-layout type identity.
 *
 * Use one distinct static const instance per supported type. The adapter must remain alive and unchanged while
 * any descriptor or compiled template refers to it. Callbacks must be reentrant when used concurrently.
 * Rendering receives the copied payload bytes, not a pointer to the original captured value. Decode those bytes
 * with memcpy into a correctly typed local value; do not cast them to a typed pointer or retain their address.
 */
typedef struct {
    /**
     * @brief Validate a field's type-specific presentation and options without accessing its value.
     * @param options Borrowed parsed options, valid only during this call.
     * @param[out] error Optional caller-owned diagnostic; use static message text on failure.
     * @return True when supported, or false on failure; an unset failure code becomes FMT_ERROR_TYPE.
     * @note NULL accepts all presentations after the core's numeric-option checks. Retains no inputs.
     */
    bool (*validate)(const fmt_options_t *options, fmt_error_t *error);
    fmt_custom_fn render; /**< Required core renderer; returns owned text released by the engine with string_free(). */
    bool numeric; /**< Apply numerical default alignment, sign insertion and sign-aware zero padding. */
    bool binding_colours; /**< Native renderer supports independent constant and variable binding colours. */
    /**
     * @brief Prefer module-owned native syntax to automatic numeric/date mask recognition.
     * @param text Borrowed complete field specification, not necessarily NUL-terminated.
     * @param length Readable byte count.
     * @return Module-owned syntax mode; FMT_SYNTAX_DEFAULT retains ordinary mask recognition.
     * @note Optional, allocation-free compile-time classification; never retains input or examines argument values.
     */
    fmt_syntax_t (*native_syntax)(const char *text, size_t length);
    /**
     * @brief Compile immutable type-owned presentation metadata once per template field.
     * @param options Borrowed validated field options; prepared is initially NULL.
     * @param[out] prepared Required destination, initially NULL; may receive owned partial state even on failure.
     * @param[out] error Optional diagnostic; use static messages.
     * @return True on success, false on failure. The template owns returned state and releases it with release().
     * @note Optional; requires release. Renderers borrow this state through options->prepared. Do not capture values
     * or freeze mutable numeric precision. Reentrant, including when a nested format template is prepared.
     */
    bool (*prepare)(const fmt_options_t *options, void **prepared, fmt_error_t *error);
    /**
     * @brief Release presentation metadata, including partial failed preparations.
     * @param prepared Owned non-NULL state returned by prepare(); all nested resources must be released.
     * @return Nothing. Must remain callable while any compiled template refers to this adapter; reentrant.
     */
    void (*release)(void *prepared);
} fmt_adapter_t;

/**
 * @brief Render a decimal coefficient using a field's compiled spreadsheet cell format mask.
 * @param options Borrowed options with non-NULL mask, valid throughout this call.
 * @param digits Required unsigned decimal coefficient, containing only ASCII digits and at least one digit.
 * @param point Decimal point position relative to the first coefficient digit; 123 with point 1 means 1.23.
 * @param negative Sign bit, retained for signed zero in a single numeric section.
 * @param[out] error Optional diagnostic destination; failures use static messages.
 * @return Owned text released with string_free(), or NULL for invalid input, unsupported range or allocation failure.
 * @note No numeric value is parsed or narrowed. Local scratch is released; independent calls are reentrant.
 */
string_t *fmt_mask_decimal(const fmt_options_t *options, const char *digits, int point, bool negative, fmt_error_t *error);

/**
 * @brief Render an exact integer ratio from native words using a compiled numeric mask.
 * @param options Borrowed options with non-NULL mask, valid throughout this call.
 * @param numerator Borrowed unsigned magnitude in least-significant-word-first order; NULL only for zero count.
 * @param numerator_count Number of readable native 64-bit numerator words; zero represents zero.
 * @param denominator Borrowed unsigned magnitude in least-significant-word-first order; must represent non-zero.
 * @param denominator_count Number of readable native 64-bit denominator words.
 * @param negative Whether the non-zero ratio is negative; zero is unsigned.
 * @param[out] error Optional diagnostic destination; failures use static messages.
 * @return Owned text released with string_free(), or NULL for invalid input, unsupported range or allocation failure.
 * @note Inputs need not be coprime. No numerical strings are parsed and no floating-point rounding intervenes.
 * Words are copied synchronously and never retained or changed; independent calls are reentrant.
 */
string_t *fmt_mask_ratio_words(const fmt_options_t *options, const uint64_t *numerator, size_t numerator_count,
                               const uint64_t *denominator, size_t denominator_count, bool negative,
                               fmt_error_t *error);

/**
 * @brief Present unsigned decimal fraction components using Unicode mathematical glyphs.
 * @param numerator Borrowed non-empty ASCII decimal magnitude, without a sign or leading zeroes except zero itself.
 * @param denominator Borrowed non-zero ASCII decimal magnitude, without a sign or leading zeroes.
 * @param negative Whether to prepend a minus sign; canonical zero should be passed without a sign.
 * @return Owned string released with string_free(), or NULL for invalid components or allocation failure.
 * A denominator of one produces ordinary integer text. Available vulgar fraction glyphs are preferred;
 * other ratios use superscript numerator, fraction slash and subscript denominator. No reduction or
 * numerical parsing occurs. Inputs are never retained or modified; independent calls are reentrant.
 */
string_t *fmt_fraction_text(const char *numerator, const char *denominator, bool negative);

/**
 * @brief Check that a decimal interval cannot cross a mask condition, calendar conversion or fraction choice.
 * @param options Borrowed compiled mask options, valid throughout the call.
 * @param first_digits Borrowed unsigned decimal coefficient for one endpoint.
 * @param first_point Decimal point position of the first endpoint.
 * @param first_negative Sign of the first endpoint.
 * @param last_digits Borrowed unsigned decimal coefficient for the other endpoint.
 * @param last_point Decimal point position of the other endpoint.
 * @param last_negative Sign of the other endpoint.
 * @return True when all condition comparisons and any calendar or fraction conversion are stable; false
 * for a crossing, invalid input or scratch-allocation failure. Endpoints may be supplied in either order.
 * Exact fraction comparisons use temporary arbitrary-sized integers, released before returning. Inputs are
 * never retained or modified; independent calls are reentrant.
 * Numeric adapters must additionally check that rounding both endpoints produces identical output.
 */
bool fmt_mask_interval_stable(const fmt_options_t *options,
                             const char *first_digits, int first_point, bool first_negative,
                             const char *last_digits, int last_point, bool last_negative);

/**
 * @brief Render a C real using a compiled spreadsheet cell format mask without narrowing its precision.
 * @param options Borrowed options with non-NULL mask.
 * @param value Copied native real, including signed zero and non-finite values.
 * @param[out] error Optional diagnostic destination.
 * @return Owned string released with string_free(), or NULL on range or allocation failure. Reentrant.
 */
string_t *fmt_mask_real(const fmt_options_t *options, long double value, fmt_error_t *error);

/**
 * @brief Render Gregorian civil components using a field's spreadsheet cell format mask date or time code.
 * @param options Borrowed options with non-NULL mask.
 * @param year Gregorian year from 1 through 9999.
 * @param month Month from 1 through 12.
 * @param day Valid day within the month.
 * @param hour Hour from 0 through 23.
 * @param minute Minute from 0 through 59.
 * @param second Seconds including a fractional part, from 0 inclusive to 60 exclusive.
 * @param[out] error Optional diagnostic destination.
 * @return Owned string released with string_free(), or NULL for invalid components or allocation failure.
 * @note Uses English calendar names and MARS conventions independently of process locale. No inputs are retained.
 */
string_t *fmt_mask_datetime(const fmt_options_t *options, int year, unsigned month, unsigned day,
                             unsigned hour, unsigned minute, double second, fmt_error_t *error);

/**
 * @brief Find the coefficient precision needed by a compiled spreadsheet cell format mask field.
 * @param options Borrowed options, possibly NULL or without a spreadsheet cell format mask plan.
 * @return Decimal digit budget including guard digits, between 64 and 20064; 64 without a plan. Fraction masks
 * reserve twice the denominator width to distinguish neighbouring rational approximations. Returns zero and
 * publishes a diagnostic for invalid dynamic mask counts or an unsupported precision budget.
 * @note Uses current named counts and global precision. This is an adapter conversion budget, not a limit on
 * exact integer input. Allocates nothing and is reentrant with independent arguments.
 */
size_t fmt_mask_precision(const fmt_options_t *options);

/**
 * @brief Opaque by-value binding; construct with FMT() or fmt_arg_*() and rename with fmt_named().
 *
 * Descriptors can be copied, returned and stored in arrays without allocation or release. Referenced resources
 * remain borrowed. The fixed-size storage permits these value semantics; its bytes are private implementation
 * data and must not be inspected, modified or serialised. A zero-initialised descriptor is invalid.
 */
typedef struct _fmt_arg_t fmt_arg_t;

/** @brief Sized public storage for an otherwise private binding representation. */
struct _fmt_arg_t {
    _Alignas(max_align_t) unsigned char storage[64]; /**< Opaque storage; use only the public constructors. */
};

/** @brief Capture an unnamed signed integer. @param value Copied integer. @return Non-owning by-value descriptor. */
fmt_arg_t fmt_arg_signed(intmax_t value);

/** @brief Capture an unnamed unsigned integer. @param value Copied integer. @return Non-owning by-value descriptor. */
fmt_arg_t fmt_arg_unsigned(uintmax_t value);

/** @brief Capture an unnamed truth value. @param value Copied truth value. @return Non-owning by-value descriptor. */
fmt_arg_t fmt_arg_bool(bool value);

/** @brief Capture an unnamed float. @param value Copied scalar. @return Descriptor retaining float default precision. */
fmt_arg_t fmt_arg_float(float value);

/** @brief Capture an unnamed double. @param value Copied scalar. @return Descriptor retaining double default precision. */
fmt_arg_t fmt_arg_double(double value);

/** @brief Capture an unnamed long double. @param value Copied scalar. @return Descriptor retaining its full precision. */
fmt_arg_t fmt_arg_long_double(long double value);

/** @brief Borrow C text. @param value Borrowed UTF-8 text or NULL. @return Descriptor valid while value remains alive. */
fmt_arg_t fmt_arg_cstring(const char *value);

/** @brief Borrow a string. @param value Borrowed string or NULL. @return Descriptor valid while value remains alive. */
fmt_arg_t fmt_arg_string(const string_t *value);

/** @brief Borrow a view. @param value Borrowed view. @return Descriptor valid while its backing text is unchanged. */
fmt_arg_t fmt_arg_view(string_view_t value);

/** @brief Borrow a rune. @param value Borrowed rune. @return Descriptor valid while its backing text is unchanged. */
fmt_arg_t fmt_arg_rune(rune_t value);

/** @brief Capture an address. @param value Pointer or NULL, never dereferenced. @return Non-owning address descriptor. */
fmt_arg_t fmt_arg_pointer(const void *value);

/**
 * @brief Copy an extension value into an opaque binding with a module-owned adapter.
 * @param adapter Borrowed immutable adapter with a renderer; must outlive the descriptor and compiled templates.
 * @param value Borrowed source bytes, copied before return; required when size is non-zero.
 * @param size Payload byte count, at most FMT_ADAPTER_CAPACITY; unused storage is zero-filled.
 * @return Unnamed allocation-free descriptor, or an invalid zero descriptor for an oversized payload, missing
 * source bytes, NULL adapter or missing renderer. Does not change the thread-local diagnostic.
 * @note Copied pointers and shallow handles retain their original borrowing rules; no resources are acquired.
 */
fmt_arg_t fmt_arg_adapter(const fmt_adapter_t *adapter, const void *value, size_t size);

/**
 * @brief Borrow a custom object with its renderer.
 * @param name Borrowed binding name or NULL; retained only in the descriptor.
 * @param value Borrowed object passed unchanged to render.
 * @param render Callback required when the argument is rendered; NULL causes a checked error.
 * @return Non-owning by-value descriptor, valid while its name, object and callback remain available.
 */
fmt_arg_t fmt_arg_custom(const char *name, const void *value, fmt_custom_fn render);

/**
 * @brief Assign an explicit name to a typed value, including values supplied as C expressions.
 * @param name Borrowed NUL-terminated name, or NULL for an unnamed positional value.
 * @param value Copied descriptor; referenced data remains borrowed.
 * @return Renamed descriptor; no allocation, failure, evaluation or ownership transfer occurs.
 */
fmt_arg_t fmt_named(const char *name, fmt_arg_t value);

/** @brief Internal real constructor selection; the qfloat header enables its own association. */
#define MARS_FMT_SELECT_QF_(value, next) next

/** @brief Internal complex constructor selection; the qcomplex header enables its own association. */
#define MARS_FMT_SELECT_QC_(value, next) next

/** @brief Internal numerical constructor selection; the number header enables its own association. */
#define MARS_FMT_SELECT_NUM_(value, next) next

#ifndef MARS_FMT_SELECT_REFERENCE_
/** @brief Optional reference-type constructor selection, enabled only by a reference header. */
#define MARS_FMT_SELECT_REFERENCE_(value, next) next
#endif

#ifndef MARS_FMT_SELECT_QUANTITY_
/** @brief Internal physical-quantity constructor selection, registered by quantity-t.h. */
#define MARS_FMT_SELECT_QUANTITY_(value, next) next
#endif

/** @brief Internal matrix constructor selection; the matrix header enables its own association. */
#define MARS_FMT_SELECT_MAT_(value, next) next

/** @brief Internal expression constructor selection; the expression header enables its own association. */
#define MARS_FMT_SELECT_EXPR_(value, next) next

/* Preserve an owning-header association registered before this formatting interface was included. */
#ifndef MARS_FMT_SELECT_DATETIME_
/** @brief Internal datetime constructor selection, registered by datetime-t.h in either include order. */
#define MARS_FMT_SELECT_DATETIME_(value, next) next
#endif

/** @brief Internal equation constructor selection, enabled by equation-t.h. */
#define MARS_FMT_SELECT_EQU_(value, next) next

/** @brief Internal notation constructor selection, enabled by TeX-t.h. */
#define MARS_FMT_SELECT_TeX_(value, next) next

/* Preserve an owning-header association registered before this interface. */
#ifndef MARS_FMT_SELECT_TS_
/** @brief Internal time-series constructor selection, registered by timeseries-t.h. */
#define MARS_FMT_SELECT_TS_(value, next) next
#endif

/** @brief Compose the enabled constructor selections; inactive hooks add no type or runtime dependency. */
#define MARS_FMT_EXTENDED_(value) \
    MARS_FMT_SELECT_QF_(value, MARS_FMT_SELECT_QC_(value, MARS_FMT_SELECT_NUM_(value, MARS_FMT_SELECT_REFERENCE_(value, \
    MARS_FMT_SELECT_MAT_(value, MARS_FMT_SELECT_EXPR_(value, MARS_FMT_SELECT_DATETIME_(value, \
    MARS_FMT_SELECT_EQU_(value, MARS_FMT_SELECT_TeX_(value, MARS_FMT_SELECT_TS_(value, \
    MARS_FMT_SELECT_QUANTITY_(value, fmt_arg_pointer)))))))))))

/**
 * @brief Select a descriptor constructor for a supported C expression.
 * @param value Supported expression, evaluated once by its selected constructor.
 * @return Non-owning descriptor; unsupported C types produce a compiler diagnostic.
 */
#define MARS_FMT_VALUE_(value) _Generic((value), \
    char: fmt_arg_signed, signed char: fmt_arg_signed, short: fmt_arg_signed, int: fmt_arg_signed, \
    long: fmt_arg_signed, long long: fmt_arg_signed, unsigned char: fmt_arg_unsigned, \
    unsigned short: fmt_arg_unsigned, unsigned int: fmt_arg_unsigned, unsigned long: fmt_arg_unsigned, \
    unsigned long long: fmt_arg_unsigned, bool: fmt_arg_bool, float: fmt_arg_float, double: fmt_arg_double, \
    long double: fmt_arg_long_double, char *: fmt_arg_cstring, const char *: fmt_arg_cstring, \
    string_t *: fmt_arg_string, const string_t *: fmt_arg_string, string_view_t: fmt_arg_view, rune_t: fmt_arg_rune, \
    void *: fmt_arg_pointer, const void *: fmt_arg_pointer, default: MARS_FMT_EXTENDED_(value))((value))

/**
 * @brief Capture an expression using its original source spelling as the binding name.
 * @param name Stringified source spelling supplied by FMT(), borrowed for the descriptor lifetime.
 * @param value Supported expression, evaluated once.
 * @return Non-owning named descriptor with the original expression's type.
 */
#define MARS_FMT_CAPTURE_(name, value) fmt_named((name), MARS_FMT_VALUE_(value))

/**
 * @brief Capture an explicitly labelled expression without evaluating the label.
 * @param name Stringified label supplied by FMT(), borrowed for the descriptor lifetime.
 * @param label Original label tokens, discarded without evaluation or requiring a declared C variable.
 * @param value Supported expression, evaluated once.
 * @return Non-owning named descriptor with the supplied expression's type.
 */
#define MARS_FMT_BIND_(name, label, value) fmt_named((name), MARS_FMT_VALUE_(value))

/**
 * @brief Select the one-expression or explicit-label capture form without inspecting the value's tokens.
 * @param form Selected internal capture macro.
 * @param ... Remaining form candidates, discarded.
 * @return The selected capture macro; no C expression is evaluated.
 */
#define MARS_FMT_FORM_(form, ...) form

/**
 * @brief Capture a supported value once, using either its source name or an explicit label.
 * @param name_or_value A value expression for FMT(value), or an unevaluated label token for FMT(name, value).
 * @param ... Optional supported C value or native value enabled by including its owning type header.
 * @return Non-owning fmt_arg_t; unsupported C types produce a compiler diagnostic.
 * @note Use FMT(name, expression) for calculated values and fmt_named() for runtime C-string names. Original
 * label spelling is preserved without macro expansion. These macros provide C type selection and name capture.
 */
#define FMT(name_or_value, ...) \
    MARS_FMT_FORM_(__VA_OPT__(MARS_FMT_BIND_,) MARS_FMT_CAPTURE_)( \
        #name_or_value, name_or_value __VA_OPT__(,) __VA_ARGS__)

/**
 * @brief Compile a template and resolve its fields against a typed argument layout.
 * @param pattern Borrowed NUL-terminated UTF-8 template; braces escape as {{ and }}.
 * @param arguments Borrowed argument array, or NULL only when count is zero; values are not retained.
 * @param count Number of arguments in the layout.
 * @param[out] error Optional diagnostic destination, also reflected by fmt_last_error().
 * @return Owned immutable template released with fmt_free(), or NULL on syntax, layout, range or allocation failure.
 * @note Copies referenced binding names and types. Automatic {} fields cannot mix with explicit numeric indices.
 * Named fields may accompany either mode. Width and precision are literal numbers, not nested replacement fields.
 * Numeric mask repetition counts may reference named integral bindings; their current values are read per render.
 */
fmt_t *fmt_compile(const char *pattern, const fmt_arg_t *arguments, size_t count, fmt_error_t *error);

/**
 * @brief Release a compiled template and its owned text and metadata.
 * @param format Owned template, invalid after return; NULL is accepted. Never release during another thread's render.
 */
void fmt_free(fmt_t *format);

/**
 * @brief Discard the calling thread's unused cached stream templates after configuration changes.
 * @note Call after changing the configured jurisdiction to refresh default currency snapshots used by fmt_print()
 * and fmt_fprint(). Explicit fmt_t objects remain immutable and must be recompiled. Active recursive stream calls
 * retain their pinned templates until they finish. Allocates nothing, transfers no ownership and cannot fail;
 * other threads manage their own caches. Does not change date-locale snapshots or the last formatting diagnostic.
 */
void fmt_cache_clear(void);

/**
 * @brief Render a compiled template using direct argument indices.
 * @param format Borrowed immutable template, valid throughout the call.
 * @param arguments Borrowed values with the names, types and ordering used at compilation; not retained or modified.
 * @param count Argument count, matching the compiled layout.
 * @param[out] error Optional diagnostic destination, also reflected by fmt_last_error().
 * @return Owned string released with string_free(), or NULL on changed layout, rendering or allocation failure.
 * @note Rendering performs no template parsing or name lookup. Borrowed objects and callbacks must be safe for any
 * concurrent use; each call owns its output and uses thread-local diagnostics.
 */
string_t *fmt_render(const fmt_t *format, const fmt_arg_t *arguments, size_t count, fmt_error_t *error);

/**
 * @brief Compile and render one template into a new string.
 * @param pattern Borrowed UTF-8 template.
 * @param arguments Borrowed typed bindings, or NULL when count is zero; values are evaluated before this call.
 * @param count Number of bindings.
 * @param[out] error Optional diagnostic destination, also reflected by fmt_last_error().
 * @return Owned string released with string_free(), or NULL on compilation or rendering failure; no inputs are retained.
 */
string_t *fmt_string_args(const char *pattern, const fmt_arg_t *arguments, size_t count, fmt_error_t *error);

/**
 * @brief Append formatted text atomically to an existing string or string_builder_t.
 * @param[in,out] out Required borrowed destination, unchanged if formatting fails.
 * @param pattern Borrowed UTF-8 template.
 * @param arguments Borrowed typed bindings, or NULL when count is zero.
 * @param count Number of bindings.
 * @param[out] error Optional diagnostic destination, also reflected by fmt_last_error().
 * @return Encoded byte count appended, or -1 on failure or output exceeding INT_MAX. Retains no inputs.
 */
int fmt_append_args(string_t *out, const char *pattern, const fmt_arg_t *arguments, size_t count, fmt_error_t *error);

/**
 * @brief Write a complete formatted result to a stream after successful rendering.
 * @param stream Required borrowed stream; not closed or retained.
 * @param pattern Borrowed UTF-8 template.
 * @param arguments Borrowed typed bindings, or NULL when count is zero.
 * @param count Number of bindings.
 * @param[out] error Optional diagnostic destination, also reflected by fmt_last_error().
 * @return Encoded byte count written, or -1 on failure or output exceeding INT_MAX. I/O failure may leave partial output.
 * @note Formatting errors write nothing. Concurrent stream use follows the stream's ordinary locking rules.
 */
int fmt_fprint_args(FILE *stream, const char *pattern, const fmt_arg_t *arguments, size_t count, fmt_error_t *error);

/**
 * @brief Read the latest formatting diagnostic on the current thread.
 * @return Borrowed thread-local record, valid until the next compile, render, output or scan operation on this thread.
 * Never free it; copy the record if it must survive later calls. Constructors and fmt_free() do not change it.
 */
const fmt_error_t *fmt_last_error(void);

/** @brief Internal typed argument-array construction; its leading sentinel permits calls with no bindings. */
#define MARS_FMT_ARGUMENTS_(...) ((const fmt_arg_t[]){{.storage = {0}}, __VA_ARGS__} + 1)

/** @brief Internal argument count; sizeof does not evaluate any binding expressions a second time. */
#define MARS_FMT_COUNT_(...) (sizeof((const fmt_arg_t[]){{.storage = {0}}, __VA_ARGS__}) / sizeof(fmt_arg_t) - 1u)

/**
 * @brief Create owned text from a template and zero or more FMT()/explicit descriptors.
 * @param pattern Borrowed template, evaluated once.
 * @param ... Typed bindings, each evaluated once; resources remain borrowed for the call.
 * @return Owned string released with string_free(), or NULL; inspect fmt_last_error() on failure.
 */
#define fmt_string(pattern, ...) \
    fmt_string_args((pattern), MARS_FMT_ARGUMENTS_(__VA_ARGS__), MARS_FMT_COUNT_(__VA_ARGS__), NULL)

/**
 * @brief Append a template and zero or more typed bindings to a string or builder.
 * @param out Borrowed destination, evaluated once.
 * @param pattern Borrowed template, evaluated once.
 * @param ... Typed bindings, evaluated once each.
 * @return Bytes appended or -1; inspect fmt_last_error(). Formatting failure preserves the destination.
 */
#define fmt_append(out, pattern, ...) \
    fmt_append_args((out), (pattern), MARS_FMT_ARGUMENTS_(__VA_ARGS__), MARS_FMT_COUNT_(__VA_ARGS__), NULL)

/**
 * @brief Print a template and zero or more typed bindings to a FILE stream.
 * @param stream Borrowed stream, evaluated once.
 * @param pattern Borrowed template, evaluated once.
 * @param ... Typed bindings, evaluated once each.
 * @return Bytes written or -1; inspect fmt_last_error(). I/O failure may leave partial output.
 */
#define fmt_fprint(stream, pattern, ...) \
    fmt_fprint_args((stream), (pattern), MARS_FMT_ARGUMENTS_(__VA_ARGS__), MARS_FMT_COUNT_(__VA_ARGS__), NULL)

/**
 * @brief Print a template and zero or more typed bindings to stdout.
 * @param pattern Borrowed template, evaluated once; include a newline explicitly when required.
 * @param ... Typed bindings, evaluated once each.
 * @return Bytes written or -1; inspect fmt_last_error(). I/O failure may leave partial output.
 */
#define fmt_print(pattern, ...) \
    fmt_fprint_args(stdout, (pattern), MARS_FMT_ARGUMENTS_(__VA_ARGS__), MARS_FMT_COUNT_(__VA_ARGS__), NULL)

/** @brief Native writable destination type for checked structured-text scanning. */
typedef enum {
    FMT_SCAN_INVALID, /**< Unsupported or uninitialised destination. */
    FMT_SCAN_CHAR, /**< One ASCII character. */
    FMT_SCAN_SIGNED_CHAR, /**< Signed char integer. */
    FMT_SCAN_UNSIGNED_CHAR, /**< Unsigned char integer. */
    FMT_SCAN_SHORT, /**< Signed short integer. */
    FMT_SCAN_UNSIGNED_SHORT, /**< Unsigned short integer. */
    FMT_SCAN_INT, /**< Signed int integer. */
    FMT_SCAN_UNSIGNED_INT, /**< Unsigned int integer. */
    FMT_SCAN_LONG, /**< Signed long integer. */
    FMT_SCAN_UNSIGNED_LONG, /**< Unsigned long integer. */
    FMT_SCAN_LONG_LONG, /**< Signed long long integer. */
    FMT_SCAN_UNSIGNED_LONG_LONG, /**< Unsigned long long integer. */
    FMT_SCAN_BOOL, /**< Boolean true/false or 0/1. */
    FMT_SCAN_TEXT, /**< Writable char array, including space for its terminating NUL. */
    FMT_SCAN_STRING, /**< Initialised owned string_t pointer, replaced only after a complete successful match. */
    FMT_SCAN_ADAPTER, /**< Module-owned staged conversion with an atomic, non-failing commit. */
    FMT_SCAN_TYPE_COUNT /**< Destination type count; never a usable type. */
} fmt_scan_type_t;

/** @brief Immutable type-owned input conversion, independent of numerical implementation types. */
typedef struct _fmt_scan_adapter_t {
    size_t size; /**< Complete destination object size; non-zero and fixed for this adapter. */
    /**
     * @brief Parse a complete captured field without changing caller-owned storage.
     * @param text Borrowed valid UTF-8 field, unchanged and never retained.
     * @param options Borrowed compiled field options; the adapter validates its presentation.
     * @param[out] prepared Required destination, initially NULL; may receive owned partial state even on failure.
     * @param[out] error Required diagnostic destination; failures use static messages.
     * @return True with non-NULL prepared state on success; false otherwise. The scanner always calls release()
     * for non-NULL state. Independent calls must be reentrant and must not alter the destination or other input.
     */
    bool (*parse)(const string_t *text, const fmt_options_t *options, void **prepared, fmt_error_t *error);
    /**
     * @brief Commit a completely parsed value after every field and literal has matched.
     * @param destination Borrowed writable object of size bytes, exclusively accessible during the scan.
     * @param prepared Owned staged state returned by parse(); release() follows this call.
     * @return Nothing; must not allocate or fail. Release the old destination and transfer any new ownership,
     * clearing transferred resources from prepared so release() cannot destroy them twice.
     */
    void (*commit)(void *destination, void *prepared);
    /**
     * @brief Release one successful, failed or already committed staging object.
     * @param prepared Non-NULL owned state from parse(), never caller-owned destination storage.
     * @return Nothing. Release all remaining resources exactly once; retain no borrowed addresses.
     */
    void (*release)(void *prepared);
} fmt_scan_adapter_t;

/**
 * @brief Opaque by-value scanning destination; create with SCAN() or fmt_scan_target().
 * Descriptors borrow their name and destination until scanning finishes. Copying them allocates nothing and
 * transfers no ownership. Their private bytes must not be inspected or modified; zero storage is invalid.
 */
typedef struct _fmt_scan_arg_t fmt_scan_arg_t;

/** @brief Sized public storage for a private scanning descriptor. */
struct _fmt_scan_arg_t {
    _Alignas(max_align_t) unsigned char storage[48]; /**< Opaque storage; use the public constructors. */
};

/**
 * @brief Describe a writable destination with an explicit type and storage capacity.
 * @param name Borrowed NUL-terminated field name, or NULL for positional scanning.
 * @param destination Borrowed writable scalar, character buffer or initialised owned string_t pointer.
 * @param type Native destination type; unsupported types are rejected by fmt_scan_args().
 * @param size Scalar object size, or total buffer capacity including the terminating NUL for FMT_SCAN_TEXT.
 * @return Non-owning descriptor; no allocation, write or diagnostic change occurs.
 * @note Prefer SCAN() for compile-time type and array-size capture. An explicit text target permits a dynamic
 * buffer when its true capacity is supplied. Destinations must remain alive and be exclusively accessible.
 */
fmt_scan_arg_t fmt_scan_target(const char *name, void *destination, fmt_scan_type_t type, size_t size);

/**
 * @brief Capture a writable object through its module's immutable input adapter.
 * @param name Borrowed field name or NULL for positional scanning.
 * @param destination Borrowed live or zero-initialised writable object; follows the adapter's ownership rules.
 * @param adapter Borrowed immutable callbacks and size, valid throughout the scan.
 * @return Allocation-free descriptor; never writes the destination or changes diagnostics. NULL or incomplete
 * adapters are rejected when scanning starts. SCAN() selects registered module adapters automatically.
 */
fmt_scan_arg_t fmt_scan_adapted_target(const char *name, void *destination, const fmt_scan_adapter_t *adapter);

#ifndef MARS_SCAN_SELECT_NUM_
/** @brief Numerical-module input selection hook, enabled by its owning type header. */
#define MARS_SCAN_SELECT_NUM_(value, next) next
#endif
#ifndef MARS_SCAN_SELECT_REFERENCE_
/** @brief Optional reference-type input selection hook, enabled by its owning type header. */
#define MARS_SCAN_SELECT_REFERENCE_(value, next) next
#endif
/** @brief Resolve a module-owned input adapter without evaluating the destination expression. */
#define MARS_SCAN_ADAPTER_(value) MARS_SCAN_SELECT_REFERENCE_(value, MARS_SCAN_SELECT_NUM_(value, NULL))

/** @brief Internal writable-type selection; pointer variables cannot masquerade as character arrays. */
#define MARS_SCAN_TYPE_(value) _Generic(&(value), \
    char *: FMT_SCAN_CHAR, signed char *: FMT_SCAN_SIGNED_CHAR, unsigned char *: FMT_SCAN_UNSIGNED_CHAR, \
    short *: FMT_SCAN_SHORT, unsigned short *: FMT_SCAN_UNSIGNED_SHORT, \
    int *: FMT_SCAN_INT, unsigned int *: FMT_SCAN_UNSIGNED_INT, \
    long *: FMT_SCAN_LONG, unsigned long *: FMT_SCAN_UNSIGNED_LONG, \
    long long *: FMT_SCAN_LONG_LONG, unsigned long long *: FMT_SCAN_UNSIGNED_LONG_LONG, \
    bool *: FMT_SCAN_BOOL, string_t **: FMT_SCAN_STRING, char **: FMT_SCAN_INVALID, \
    default: _Generic((value), char *: FMT_SCAN_TEXT, default: FMT_SCAN_INVALID))

/** @brief Internal named destination capture; evaluates its destination address once. */
#define MARS_SCAN_CAPTURE_(name, value) \
    (MARS_SCAN_ADAPTER_(value) ? fmt_scan_adapted_target((name), &(value), MARS_SCAN_ADAPTER_(value)) : \
     fmt_scan_target((name), &(value), MARS_SCAN_TYPE_(value), sizeof(value)))

/** @brief Internal explicit-label capture; label tokens are not evaluated. */
#define MARS_SCAN_BIND_(name, label, value) MARS_SCAN_CAPTURE_(name, value)

/**
 * @brief Capture a writable destination's name, C type and full array capacity.
 * @param name_or_value Writable scalar/array for SCAN(value), or an unevaluated label for SCAN(name, value).
 * @param ... Optional writable destination for the explicit-label form; its address is evaluated once.
 * @return Borrowing fmt_scan_arg_t; unsupported or read-only destinations fail scanning without any write.
 * @note Character buffers must be arrays, not char pointer variables; use fmt_scan_target() with the actual
 * capacity for dynamic buffers. string_t pointers must initially be NULL or uniquely owned and valid for
 * string_free(); a successful scan frees their preceding value. Independent destination objects must not overlap.
 */
#define SCAN(name_or_value, ...) \
    MARS_FMT_FORM_(__VA_OPT__(MARS_SCAN_BIND_,) MARS_SCAN_CAPTURE_)( \
        #name_or_value, name_or_value __VA_OPT__(,) __VA_ARGS__)

/**
 * @brief Match complete text and commit all typed destinations together.
 * @param input Borrowed native input string, not retained; may alias a destination because writes are staged.
 * @param pattern Borrowed brace template with automatic, indexed or named fields and exact literal separators.
 * @param arguments Borrowed destinations, each referenced once, or NULL when count is zero. Storage must not overlap.
 * @param count Destination count; every supplied destination must occur in the template.
 * @param[out] error Optional diagnostic, also published through fmt_last_error(); offsets refer to the template.
 * @return True on a complete match; false on syntax/type/range/encoding/allocation failure, preserving every
 * destination and its ownership. Input signs do not permit negative unsigned values, and integer overflow is rejected.
 * @note Integer presentations d, b, o, x and X select the base; types otherwise infer decimal. Char captures one
 * ASCII byte; text captures up to the next exact literal, or the remainder for a final field, including empty text.
 * Use separators between variable-length fields. No whitespace is skipped, and matching does not backtrack.
 * Module-owned objects use their registered input adapter; output masks, padding and scanf percent syntax
 * are not input presentations. Unregistered floating-point and object destinations are rejected.
 * Native string length is used directly; embedded NUL bytes are rejected as invalid structured text.
 * Reentrant with separate destinations; no inputs or compiled metadata are retained after the call.
 */
bool fmt_scan_args(const string_t *input, const char *pattern, const fmt_scan_arg_t *arguments, size_t count,
                    fmt_error_t *error);

/**
 * @brief Match a C input string with the same atomic typed scanning rules as fmt_scan_args().
 * @param input Borrowed NUL-terminated input, not retained; may alias destination storage.
 * @param pattern Borrowed brace template with exact literal separators.
 * @param arguments Borrowed, distinct writable destinations, or NULL when count is zero.
 * @param count Destination count; every destination must occur once in the pattern.
 * @param[out] error Optional diagnostic, also available through fmt_last_error().
 * @return True after a complete match and commit; false preserves all destinations and ownership.
 * @note C string length is measured once. SCAN() capacity, native range and unsupported-option rules are
 * identical to fmt_scan_args(); independent calls with separate destinations are reentrant.
 */
bool fmt_scan_cstr_args(const char *input, const char *pattern, const fmt_scan_arg_t *arguments, size_t count,
                         fmt_error_t *error);

/** @brief Internal scanning-array construction; its leading sentinel permits calls without destinations. */
#define MARS_SCAN_ARGUMENTS_(...) ((const fmt_scan_arg_t[]){{.storage = {0}}, __VA_ARGS__} + 1)

/** @brief Internal scanning count; sizeof does not evaluate destination expressions a second time. */
#define MARS_SCAN_COUNT_(...) (sizeof((const fmt_scan_arg_t[]){{.storage = {0}}, __VA_ARGS__}) / sizeof(fmt_scan_arg_t) - 1u)

/**
 * @brief Scan complete structured text into zero or more SCAN() destinations atomically.
 * @param input Borrowed string_t pointer or C string, evaluated once; native strings use their stored length.
 * @param pattern Borrowed brace template, evaluated once.
 * @param ... Typed writable destinations, each captured once; none change when scanning fails.
 * @return True on a complete match, or false; inspect fmt_last_error() for the diagnostic.
 */
#define fmt_scan(input, pattern, ...) \
    _Generic((input), string_t *: fmt_scan_args, const string_t *: fmt_scan_args, \
             default: fmt_scan_cstr_args)((input), (pattern), MARS_SCAN_ARGUMENTS_(__VA_ARGS__), \
                                          MARS_SCAN_COUNT_(__VA_ARGS__), NULL)

#endif
