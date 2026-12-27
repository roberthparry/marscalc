/**
 * @file number_integer.h
 * @brief Declaration-only integer construction, exact text and transactional ownership helpers.
 *
 * Integer family implementations share these small operations without inspecting
 * any concrete payload layout. Public callers use number-t.h.
 *
 * This interface is private to Number and its own verification clients. Other modules use
 * number-t.h or the controlled Number facades in src/internal/.
 *
 */
#pragma once
#if !defined(MARS_NUMBER_INTEGER_INTERNAL_ACCESS) && \
    (!defined(__INTELLISENSE__) || !defined(__INCLUDE_LEVEL__) || __INCLUDE_LEVEL__ > 0)
#error "Define MARS_NUMBER_INTEGER_INTERNAL_ACCESS immediately before this header"
#endif

#include "number-t.h"

/**
 * @brief Test concrete integer storage before entering word-level arithmetic.
 * @param number Borrowed public handle, unchanged and never retained; cleared input is permitted.
 * @return True for inline or arbitrary-width integer storage, false for every other representation.
 * This allocation-free predicate does not admit integral floating or real-valued complex storage.
 * Public mathematical integrality is num_is_integer(); kernels use this stricter controlled contract.
 * No ownership transfer, default change or failure occurs; immutable calls are reentrant.
 */
bool num_integer_storage(number_t number);

/**
 * @brief Capture a mathematically integral real value as exact native integer storage.
 * @param number Borrowed live value, unchanged; real-axis complex values are accepted.
 * @return Independent exact integer released with num_destroy(), or invalid with EDOM for a non-integral,
 * non-real or non-finite value, or after allocation/range failure. Named irrational constants are rejected
 * independently of their current rounded digits. Defaults remain unchanged; ordinary temporary scopes apply.
 */
number_t num_integer_capture(number_t number);

/**
 * @brief Shift an integer right with division rounded towards negative infinity.
 * @param number Borrowed exact integer, unchanged and never retained.
 * @param bits Signed distance; a negative distance shifts left exactly.
 * @return Independent exact owner released with num_destroy(), or invalid on domain, range or allocation failure.
 * This controlled arithmetic shift supports internal integer algorithms; the public num_shr() truncates towards zero.
 */
number_t number_shr_floor(number_t number, long bits);

/**
 * @brief Shift an integer left, using floor division when the distance is negative.
 * @param number Borrowed exact integer, unchanged and never retained.
 * @param bits Signed shift distance, with no fixed-width wrap.
 * @return Independent exact owner released with num_destroy(), or invalid on domain, range or allocation failure.
 * Internal algorithms use this paired convention; the public num_shl() reverses to truncating right division.
 */
number_t number_shl_floor(number_t number, long bits);

/**
 * @brief Preserve checked public left-shift semantics outside the native direct-dispatch domain.
 * @param number Borrowed numerical value; integral real-axis values are captured exactly when needed.
 * @param bits Signed distance; negative distances truncate towards zero, including LONG_MIN.
 * @return Independent exact result released with num_destroy(), or invalid after domain, range or allocation failure.
 * Inputs and defaults remain unchanged. Available only with the native public shift entries; ordinary scopes apply.
 */
number_t num_shl_fallback(number_t number, long bits);

/**
 * @brief Preserve checked public right-shift semantics for signed or converted inputs.
 * @param number Borrowed numerical value; integral real-axis values are captured exactly when needed.
 * @param bits Signed distance; positive distances truncate towards zero and negative distances shift left exactly.
 * @return Independent exact result released with num_destroy(), or invalid after domain, range or allocation failure.
 * Inputs and defaults remain unchanged. Available only with the native public shift entries; ordinary scopes apply.
 */
number_t num_shr_fallback(number_t number, long bits);

/**
 * @brief Preserve complete binary64 conversion outside the native exact short-integer domain.
 * @param number Borrowed numerical value, unchanged and never retained.
 * @return The same nearest binary64 value as num_to_double(), including its non-finite and complex-value rules.
 * Does not change hardware rounding or default precision. Linked only with native short-conversion entry points;
 * independent calls are reentrant and allocate only when the original representation requires conversion work.
 */
double num_to_double_fallback(number_t number);

/**
 * @brief Retain checked signed-long conversion after primitive native admission declines.
 * @param number Borrowed integer handle, unchanged and never retained.
 * @param[out] value Required destination, changed only when the exact value fits a signed long.
 * @return True on success; false for NULL output, invalid/non-integer storage or range failure, preserving
 * the destination and errno. No allocation, default or host-mode changes occur; immutable calls are reentrant.
 */
bool num_to_long_fallback(number_t number, long *value);

/**
 * @brief Retain checked unsigned-long conversion after primitive native admission declines.
 * @param number Borrowed integer handle, unchanged and never retained.
 * @param[out] value Required destination, changed only for an exact non-negative value fitting unsigned long.
 * @return True on success; false for NULL output, invalid/non-integer storage or range failure, preserving
 * the destination and errno. No allocation, defaults or host mode are changed; immutable calls are reentrant.
 */
bool num_to_ulong_fallback(number_t number, unsigned long *value);

/**
 * @brief Complement an integer's infinite two's-complement bit sequence.
 * @param number Borrowed exact integer, unchanged and never retained.
 * @return Independent exact value -(number+1), released with num_destroy(), or invalid after domain/allocation failure.
 * The public num_bit_not() instead complements the significant bits of a non-negative integer.
 */
number_t number_complement(number_t number);

/** @brief Checked borrowed-span limits shared by bounded-division producers and finite consumers. */
enum {
    /** @brief Maximum prepared numerator words, bounding the recursive automatic scratch frame. */
    NUM_INTEGER_BOUNDED_DIVIDEND_WORDS = 1024,
    /** @brief Maximum normalised divisor words within that checked frame. */
    NUM_INTEGER_BOUNDED_DIVISOR_WORDS = 512
};

/** @brief Checked input-word limit shared by partial-product producers and finite rounding consumers. */
enum {
    /** @brief Maximum equal-length magnitude, bounding recursive products and automatic corner storage. */
    NUM_INTEGER_UPPER_PRODUCT_WORDS = 512
};

/** @brief Exact bounded unsigned division result, returned by value without retained storage. */
typedef struct _number_digit_division_t {
    uint64_t quotient; /**< Exact one-word quotient, proved to fit before calling the kernel. */
    uint64_t remainder; /**< Exact remainder, strictly below the positive divisor. */
} number_digit_division_t;

/**
 * @brief Divide a two-word unsigned numerator through the selected integer digit kernel.
 * @param high Upper numerator word, strictly below divisor.
 * @param low Lower numerator word.
 * @param divisor Positive unsigned divisor; callers establish both scalar bounds before dispatch.
 * @return Exact quotient and remainder by value. Invalid scalar bounds are unsupported.
 * No allocation, ownership transfer or retained storage occurs; independent calls are reentrant.
 * This controlled arithmetic result exposes no integer owner or private kernel representation.
 */
number_digit_division_t num_integer_divide_digit(uint64_t high, uint64_t low, uint64_t divisor);

/**
 * @brief Divide a borrowed word span by a positive two-word magnitude without numerical owners.
 * @param[out] quotient Writable count-1 words, possibly exactly aliasing input; partial overlaps are unsupported.
 * @param[out] remainder Two writable words, disjoint from quotient; may exactly alias input.
 * @param input Borrowed least-significant-first magnitude, unchanged except for the permitted output aliases.
 * @param count Significant input length, at least two, established by the caller.
 * @param divisor Positive two-word divisor with a non-zero high word, passed by value.
 * @return Significant quotient length, possibly zero. Both remainder words are initialised. The selected
 * integer kernel allocates nothing, retains no addresses and cannot fail under the stated preconditions.
 * Independent spans permit concurrent calls; immutable input remains live throughout the call.
 */
size_t num_integer_divide_pair_words(uint64_t *quotient, uint64_t *remainder, const uint64_t *input,
                                      size_t count, unsigned __int128 divisor);

/**
 * @brief Reduce two native unsigned magnitudes without creating numerical owners.
 * @param left First magnitude, passed by value; zero is permitted.
 * @param right Second magnitude, passed by value; zero is permitted.
 * @return Their non-negative GCD; zero only for two zero inputs. No allocation, retained storage or
 * failure occurs. The selected integer kernel supplies the implementation; calls are reentrant.
 */
uint64_t num_integer_gcd_word(uint64_t left, uint64_t right);

/**
 * @brief Reduce two unsigned two-word magnitudes without creating numerical owners.
 * @param left First native 128-bit magnitude, passed by value; zero is permitted.
 * @param right Second native 128-bit magnitude, passed by value; zero is permitted.
 * @return Their non-negative GCD, or zero for two zero arguments. No allocation, retained storage or
 * failure occurs. Native and portable builds share this controlled interface; calls are reentrant.
 */
unsigned __int128 num_integer_gcd_pair(unsigned __int128 left, unsigned __int128 right);

/**
 * @brief Reduce an immutable magnitude against a positive native word without numerical owners.
 * @param words Borrowed normalised magnitude, readable for count entries; NULL is allowed for zero count.
 * @param count Significant magnitude length; the source is unchanged and never retained.
 * @param divisor Positive word argument, passed by value; zero is unsupported.
 * @return Their positive GCD, or zero with EINVAL for invalid arguments. No allocation occurs.
 * Independent calls are reentrant.
 */
uint64_t num_integer_gcd_span_word(const uint64_t *words, size_t count, uint64_t divisor);

/** @brief Read-only magnitude view; concrete owners and writable representations remain private. */
typedef struct _number_integer_view_t {
    const uint64_t *words; /**< Borrowed least-significant-first magnitude; NULL permitted for zero length. */
    size_t count; /**< Significant readable word count; zero denotes numerical zero. */
    bool negative; /**< Whether the non-zero integer is negative. */
    uint64_t native[2]; /**< Captured signed-inline magnitude when needed; otherwise unspecified. Never modify it. */
} number_integer_view_t;

/**
 * @brief Divide immutable positive magnitudes into caller-owned quotient and remainder spans.
 * @param[out] quotient Writable max(0,dividend->count-divisor->count+1) words; may exactly alias dividend.
 * NULL permits zero capacity; partial overlaps are unsupported.
 * @param[out] remainder Disjoint writable divisor->count words, fully initialised on success.
 * @param dividend Borrowed normalised magnitude; zero permits NULL words and sign is ignored.
 * @param divisor Borrowed non-zero normalised magnitude; sign is ignored and zero is rejected.
 * @return Significant quotient count, or SIZE_MAX with EINVAL/ENOMEM/EOVERFLOW on invalid input or scratch failure.
 * Other input/output spans must not overlap. Small divisions use automatic scratch; wide scratch is released
 * before return. No numerical owners or retained addresses are created. Independent calls are reentrant.
 */
size_t num_integer_divide_words(uint64_t *quotient, uint64_t *remainder,
                                const number_integer_view_t *dividend, const number_integer_view_t *divisor);

/** @brief Consume a prepared bounded normalised dividend without copying or allocating scratch.
 * @param[out] quotient Disjoint writable count-divisor_count+1 words, fully initialised and never retained.
 * @param[in,out] dividend Writable count+1 words with dividend[count] initially zero. On return its first
 * divisor_count words contain the complete exact remainder; the remaining words are scratch.
 * @param count Significant dividend length, at least divisor_count.
 * @param divisor Borrowed disjoint divisor_count words, with the most significant bit set, unchanged.
 * @param divisor_count Normalised divisor length from three through sixteen words.
 * @return Significant quotient length. Valid caller-prepared spans cannot fail. No allocation, owners,
 * retained addresses or rounding occur; independent disjoint calls are reentrant.
 */
size_t num_integer_divide_normalised_words(uint64_t *quotient, uint64_t *dividend, size_t count,
                                            const uint64_t *divisor, size_t divisor_count);

/**
 * @brief Bound a quotient by omitting low triangular products and retaining a conservative residual bound.
 * @param[out] quotient Disjoint writable count-divisor_count+2 words, fully initialised; never retained.
 * @param[in,out] dividend Borrowed count+1 words, consumed as scratch; dividend[count] must initially be zero.
 * @param count Significant dividend length, at least divisor_count and at most NUM_INTEGER_BOUNDED_DIVIDEND_WORDS.
 * @param divisor Borrowed divisor_count words with the top bit set, unchanged and disjoint from outputs.
 * @param divisor_count Divisor length from three through NUM_INTEGER_BOUNDED_DIVISOR_WORDS, proved by the caller.
 * @return Canonical length of upper quotient Q, where the exact floor quotient q satisfies
 * Q-(2*(count-divisor_count+2)+4) <= q <= Q. Four units bound the final discarded digit estimate;
 * the consumed dividend is not an exact remainder.
 * No allocation, failure or errno change occurs for valid spans; independent calls are reentrant.
 * Finite callers must use the complete bound when deciding rounding, falling back when it is ambiguous.
 */
size_t num_integer_divide_bounded_words(uint64_t *quotient, uint64_t *dividend, size_t count,
                                       const uint64_t *divisor, size_t divisor_count);

/**
 * @brief Bound a large quotient using checked dynamic recursive workspace.
 * @param[out] quotient Disjoint count-divisor_count+2 writable words; never retained.
 * @param[in,out] dividend Writable count+1 scratch words, initially zero at dividend[count]; destroyed.
 * @param count Significant dividend length, at least divisor_count+24; its workspace bound is checked.
 * @param divisor Borrowed disjoint divisor_count words with their top bit set; unchanged and never retained.
 * @param divisor_count Divisor length at least 48, established by the caller.
 * @return Significant length of upper quotient Q, with exact floor q satisfying
 * Q-(2*(count-divisor_count+2)+4)<=q<=Q; SIZE_MAX on invalid arguments, allocation or size failure.
 * Failures set EINVAL, ENOMEM or EOVERFLOW. All dynamic scratch is released before returning.
 * The final dividend is not an exact remainder; finite consumers must certify the complete quotient
 * enclosure before rounding. Independent disjoint calls are reentrant; no floating policy is changed.
 */
size_t num_integer_divide_bounded_wide_words(uint64_t *quotient, uint64_t *dividend, size_t count,
                                             const uint64_t *divisor, size_t divisor_count);

/**
 * @brief Divide a fixed-width unsigned span by one positive word without reciprocal preparation.
 * @param[out] quotient Writable count words, fully initialised; may exactly alias dividend.
 * @param dividend Borrowed least-significant-first span of count words, allowing leading zeros.
 * @param count Readable and writable word count; zero permits NULL spans.
 * @param divisor Positive word, passed by value. Zero is outside this controlled kernel's preconditions.
 * @return Exact remainder below divisor. No allocation, failure, errno change or retained storage occurs.
 * Partial overlap is unsupported. This short-span kernel avoids a separate call for each quotient digit;
 * longer integer divisions retain their reciprocal/block plans. Independent calls are reentrant.
 */
uint64_t num_integer_divide_word_span(uint64_t *quotient, const uint64_t *dividend, size_t count, uint64_t divisor);

/**
 * @brief Compute an independently owned GCD from two already decoded integer magnitudes.
 * @param left Borrowed normalised magnitude, unchanged and never retained; zero length permits NULL words.
 * @param right Borrowed normalised magnitude with the same lifetime rules; signs are ignored.
 * @return Owned non-negative integer released with num_destroy(), or invalid with EINVAL/ENOMEM/EOVERFLOW.
 * Shares the ordinary integer GCD algorithm and scope policy. Temporary scratch is released before return;
 * independent calls are reentrant and no borrowed descriptor can escape.
 */
number_t num_integer_gcd_views(const number_integer_view_t *left, const number_integer_view_t *right);

/**
 * @brief Evaluate an exact operation using four read-only temporary integer handles.
 * @param values Four borrowed integers, valid only for this callback; never mutate, destroy or retain them.
 * @param views The same four immutable magnitudes; their original native digit buffers remain live for this call.
 * @param option Operation-specific flag passed unchanged by num_integer_apply_views().
 * @return Independently owned result released with num_destroy(), or invalid on failure. A borrowed input
 * must be cloned before returning it. Ordinary temporary scopes apply only to newly owned results.
 */
typedef number_t (*number_integer_views_fn)(const number_t values[4],
                                             const number_integer_view_t views[4], bool option);

/**
 * @brief Evaluate four immutable magnitude views without allocating component owners.
 * @param views Four normalised magnitudes, with non-NULL words for positive counts; unchanged and not retained.
 * @param operation Required callback; its temporary handles expire when it returns.
 * @param option Operation-specific flag forwarded unchanged to operation.
 * @return The callback's independent owning result, or invalid with EINVAL for invalid arguments. Release
 * with num_destroy(). Concrete descriptor layouts remain private; no scratch escapes and independent calls
 * are reentrant. The callback must honour its read-only lifetime and ownership contract.
 */
number_t num_integer_apply_views(const number_integer_view_t views[4],
                                  number_integer_views_fn operation, bool option);

/**
 * @brief Multiply two immutable magnitudes directly into caller-owned result storage.
 * @param output Disjoint writable span of left->count + right->count words; never retained.
 * @param left Borrowed normalised magnitude, unchanged; its sign is ignored.
 * @param right Borrowed normalised magnitude, unchanged; its sign is ignored.
 * @return Significant result count, including zero for a zero operand, or SIZE_MAX on invalid input,
 * scratch allocation or size failure with errno set. Base cases allocate nothing; wider recursive products
 * release their temporary scratch before returning. Independent disjoint calls are reentrant.
 */
size_t num_integer_product_words(uint64_t *output, const number_integer_view_t *left,
                                 const number_integer_view_t *right);

/**
 * @brief Multiply already validated unsigned spans using the shared exact integer product selection.
 * @param[out] output Disjoint writable left_count + right_count words; required and never retained.
 * @param left Borrowed normalised least-significant-first words, unchanged; NULL allowed for zero count.
 * @param left_count Readable left length established by the owning numerical caller.
 * @param right Borrowed normalised words, unchanged; may equal left for a square or be NULL for zero count.
 * @param right_count Readable right length; caller proves the complete output capacity without overflow.
 * @return Significant result count, including zero, or SIZE_MAX with ENOMEM/EOVERFLOW for scratch failure.
 * No descriptor validation or numerical rounding is repeated. Base cases allocate nothing; recursive
 * scratch is released before return. Input storage never escapes and disjoint independent calls are reentrant.
 */
size_t num_integer_product_span(uint64_t *output, const uint64_t *left, size_t left_count,
                                const uint64_t *right, size_t right_count);

/**
 * @brief Raise a validated unsigned magnitude using the shared exact integer power kernels.
 * @param[out] output Disjoint writable count*exponent+1-word result span, never retained.
 * @param base Borrowed normalised non-zero magnitude, unchanged and live throughout the call.
 * @param count Positive readable base length; the caller proves the complete output capacity.
 * @param exponent Integer exponent greater than two.
 * @return Significant result length, or SIZE_MAX with ENOMEM/EOVERFLOW after scratch allocation or size failure.
 * Reusable alternating buffers and multiplication scratch are released before return. No numerical owners,
 * rounding or default changes occur; valid disjoint spans permit independent reentrant calls.
 */
size_t num_integer_power_span(uint64_t *output, const uint64_t *base, size_t count, unsigned long exponent);

/**
 * @brief Enclose the upper words of a bounded equal-length unsigned product without numerical owners.
 * @param[out] output Disjoint writable count+1 words, all initialised and never retained.
 * @param left Borrowed least-significant-first magnitude, readable for count words and unchanged.
 * @param right Borrowed magnitude of the same length, unchanged; may equal left for a square.
 * @param count Validated word length from two through NUM_INTEGER_UPPER_PRODUCT_WORDS; leading zeros are allowed.
 * @return Nothing; the output magnitude Q satisfies Q <= left*right/2^(64*(count-1)) < Q+2*count.
 * The omitted partial products are bounded, not rounded speculatively. A floating caller must certify
 * its own endpoint rounding before accepting Q. No allocation, failure, errno change, retained address
 * or floating operation occurs; independent disjoint calls are reentrant. Invalid spans are unsupported.
 */
void num_integer_product_upper_words(uint64_t *output, const uint64_t *left, const uint64_t *right, size_t count);

/**
 * @brief Enclose a wide product with an overlapping recursive block and two short boundary products.
 * @param[out] output Disjoint writable count+guard_words words, initialised on success and never retained.
 * @param left Borrowed normalised unsigned magnitude of count words, unchanged.
 * @param right Borrowed normalised magnitude of the same length; may equal left for a square.
 * @param count Validated input length from 32 through NUM_INTEGER_UPPER_PRODUCT_WORDS words.
 * @param guard_words Retained guard-word count, either two or three, established by the floating caller.
 * @return true on success, with Q <= left*right/2^(64*(count-guard_words)) < Q+3*2^64; false with EOVERFLOW
 * if product scratch planning overflows. The checked input limit bounds automatic scratch;
 * there is no heap allocation or retained state.
 * Callers certify their own rounding from both endpoints; invalid spans and partial overlaps are unsupported.
 * This controlled integer approximation changes no floating environment and independent calls are reentrant.
 */
bool num_integer_product_block_upper_words(uint64_t *output, const uint64_t *left,
                                            const uint64_t *right, size_t count, unsigned guard_words);

/** @brief Multiply two already validated two-word magnitudes through their prepared concrete kernel.
 * @param[out] output Disjoint writable four-word result, fully initialised and never retained.
 * @param left Borrowed two-word magnitude with a non-zero high word, unchanged and never retained.
 * @param right Borrowed two-word magnitude with a non-zero high word; may equal left for a square.
 * @return Significant product length, three or four. Callers establish the unchecked span bounds;
 * there is no allocation, failure, errno change or retained state. Independent calls are reentrant.
 */
size_t num_integer_product_pair(uint64_t *output, const uint64_t *left, const uint64_t *right);

/**
 * @brief Multiply two fixed two-word spans without normalising or measuring either input or result.
 * @param[out] output Required disjoint four-word destination, fully written and never retained.
 * @param left Required borrowed two-word unsigned span; either or both words may be zero.
 * @param right Required borrowed two-word unsigned span, allowed to equal left, unchanged and never retained.
 * @return No value. The caller establishes valid spans and output disjointness; there is no allocation,
 * failure, errno change or retained state. Independent immutable calls are reentrant. Fixed-radix
 * consumers use this declaration-only interface when their output grid determines its retained size.
 */
void num_integer_multiply_pair_span(uint64_t *output, const uint64_t *left, const uint64_t *right);

/**
 * @brief Extract an exact bounded square root and remainder without creating integer owners.
 * @param[out] root Disjoint writable (input->count+1)/2 words; only the returned significant span is written.
 * @param[out] remainder Disjoint writable input->count words, distinct from both input and root.
 * @param input Borrowed unsigned normalised magnitude containing at most sixteen words; sign is ignored.
 * @return Significant root count, zero for zero input, or SIZE_MAX with EINVAL for invalid spans or size.
 * The remainder span is fully initialised and equals input minus root squared. Selected exact integer
 * root kernels use automatic scratch only; no addresses escape. Immutable disjoint calls are reentrant.
 */
size_t num_integer_sqrt_words(uint64_t *root, uint64_t *remainder, const number_integer_view_t *input);

/**
 * @brief Return the exact floor square root of a two-word unsigned magnitude.
 * @param low Least-significant word, copied and never retained.
 * @param high Most-significant word, including zero, copied and never retained.
 * @return Exact root fitting one word. There is no allocation or failure for valid word arguments.
 * The selected word kernel preserves the host rounding mode; independent calls are reentrant.
 * Floating-point status flags may be raised by a checked estimate, but no approximation is accepted unchecked.
 */
uint64_t num_integer_sqrt_pair(uint64_t low, uint64_t high);

/**
 * @brief Extract an arbitrary-width exact floor square root without constructing integer owners.
 * @param[out] root Disjoint writable (input->count+1)/2-word span, distinct from input; never retained.
 * @param input Borrowed canonical unsigned magnitude, unchanged. A zero count may have NULL words and root.
 * @return Significant root length, zero for zero, or SIZE_MAX with EINVAL/ENOMEM/EOVERFLOW on failure.
 * No remainder is produced. The selected exact root kernel uses bounded automatic scratch through
 * 1024 workspace words and one temporary allocation above that limit, released before returning.
 * Failed scratch allocation leaves the destination unchanged. Immutable disjoint calls are reentrant.
 */
size_t num_integer_sqrt_floor_words(uint64_t *root, const number_integer_view_t *input);

/**
 * @brief Round a normalised non-negative square root directly onto a selected binary grid.
 * @param input Borrowed unchanged least-significant-first words with input[count-1] at least 2^62.
 * @param count Even input length of at least two words; no address is retained.
 * @param discarded Number of low root bits removed, from zero through 128 and at most count*32.
 * Zero selects an ordinary rounded integer root and requires an exact integer radicand.
 * @param source_tail True when the input has an additional positive fractional tail smaller than one;
 * must be false when discarded is zero.
 * @param[out] root Required disjoint writable count/2+1-word span; only the returned span is initialised.
 * @return Significant nearest-even rounded length of sqrt(input+tail)/2^discarded, including zero,
 * or SIZE_MAX with EINVAL/ENOMEM/EOVERFLOW. Invalid arguments and allocation failure leave output
 * unchanged. A complete integer enclosure settles ordinary cases; larger roots may also use bounded
 * quotient division. Ambiguous midpoint cases compute the exact root and its remainder, reusing retained
 * correction state where available. Scratch is released before return; immutable independent calls are
 * reentrant. No owning integer values are constructed.
 */
size_t num_integer_sqrt_rounded_words(const uint64_t *input, size_t count, unsigned discarded,
                                      bool source_tail, uint64_t *root);

/** @brief Automatic-storage threshold for the general integer-root interface below. */
enum { NUMBER_INTEGER_ROOT_WORDS = 15 };

/**
 * @brief Extract an unsigned floor root and an optional exact inexactness witness.
 * @param input Borrowed normalised magnitude; sign is ignored. Spans through NUMBER_INTEGER_ROOT_WORDS
 * allocate no scratch; wider spans reserve and release checked private workspace.
 * Its words may be NULL only for zero count, and no input word is modified or retained.
 * @param degree Root order, at least three; orders beyond the input bit length are supported.
 * @param[out] root Required disjoint span of at least max(input->count,1) words. Only the returned
 * significant span is initialised; remaining words are unspecified and no address escapes.
 * @param[out] inexact Optional destination, true exactly when the input is not the root's exact power.
 * @return Significant floor-root word count, zero for zero input, or SIZE_MAX with EINVAL for invalid
 * arguments, ENOMEM for scratch failure or EOVERFLOW for unrepresentable lengths. Invalid arguments leave outputs unchanged;
 * floating search seeds are verified by exact integer arithmetic in every incoming rounding mode.
 * Disjoint immutable inputs and their outputs permit concurrent independent calls.
 */
size_t num_integer_root_words(const number_integer_view_t *input, unsigned long degree,
                                uint64_t *root, bool *inexact);

/**
 * @brief Round a non-negative cube root directly to a coarser binary grid.
 * @param input Borrowed normalised unsigned magnitude, unchanged and never retained; sign is ignored.
 * Its words may be NULL only for zero count. Wider inputs use checked, temporary private workspace.
 * @param discarded Number of root bits to discard, from two through 63.
 * @param source_tail True when input also has an unspecified positive fractional tail below one unit.
 * @param[out] root Required disjoint max(input->count,1)-word destination; only the returned span is initialised.
 * @return Significant nearest-even rounded length of cuberoot(input+tail)/2^discarded, zero for zero input,
 * or SIZE_MAX with EINVAL/ENOMEM/EOVERFLOW. Invalid arguments leave output unchanged. Exact midpoint
 * decisions retain all relevant input information; a proven interval settles other results without
 * unnecessary exact digits. No addresses escape and independent immutable calls are reentrant.
 */
size_t num_integer_cube_root_rounded_words(const number_integer_view_t *input, unsigned discarded,
                                            bool source_tail, uint64_t *root);

/**
 * @brief Round a non-negative integer-order root without constructing a numerical owner.
 * @param input Borrowed normalised magnitude, unchanged and never retained; its sign is ignored.
 * Its words may be NULL only for zero count. Wider spans use checked temporary private scratch.
 * @param degree Root order, at least three; orders above the input bit length are supported.
 * @param discarded Low root bits removed, from two through 63.
 * @param source_tail Whether the mathematical input has a positive fraction below one integer unit.
 * @param[out] root Required disjoint max(input->count,1)-word destination; only the returned span is initialised.
 * @return Significant nearest-even result length after dividing the root by 2^discarded, zero for
 * rounded zero, or SIZE_MAX with EINVAL/ENOMEM/EOVERFLOW. Invalid arguments leave the output unchanged.
 * Exact midpoint decisions retain the full input; proved prefix intervals can omit irrelevant digits.
 * No source or scratch escapes and immutable independent calls preserve the host mode and are reentrant.
 */
size_t num_integer_root_rounded_words(const number_integer_view_t *input, unsigned long degree,
                                       unsigned discarded, bool source_tail, uint64_t *root);

/**
 * @brief Extract a normalised bounded floor root and an exact non-zero-remainder indicator.
 * @param[out] root Disjoint writable count/2-word floor root, fully initialised; never retained.
 * @param input Borrowed count-word magnitude with input[count-1] >= 2^62, unchanged and never retained.
 * @param count Even normalised input length from two through sixteen words.
 * @return True exactly when input is not a perfect square. No allocation or failure occurs for
 * valid spans. The selected native/portable exact root kernel supplies the rounding witness;
 * no approximate floating result is accepted without integer verification. Calls are reentrant.
 */
bool num_integer_sqrt_normalised_words(uint64_t *root, const uint64_t *input, size_t count);

/**
 * @brief Bound a normalised short real square root before its final integer correction.
 * @param[out] root Required disjoint span of count/2 words, fully written with an upper integer estimate.
 * @param input Borrowed unchanged least-significant-first magnitude; its high word is at least 2^62.
 * @param count Even input word count from six through sixteen, established by the finite arithmetic caller.
 * @return No value. For valid spans, the estimate is floor(sqrt(input)) or that integer plus one;
 * the real square root is therefore strictly between estimate-1 and estimate+1, except the exact lower
 * endpoint may be attained. The caller must certify the whole enclosure's rounding or use the exact
 * kernel. No allocation, retained storage, errno change or failure occurs; independent calls are reentrant.
 */
void num_integer_sqrt_normalised_estimate_words(uint64_t *root, const uint64_t *input, size_t count);

/**
 * @brief Estimate a normalised four-word real square root with a proved one-integer-unit enclosure.
 * @param input Borrowed four-word unsigned magnitude with input[3] >= 2^62, unchanged and never retained.
 * @return Integer estimate e satisfying e-1 <= sqrt(input) < e+1. No allocation or failure occurs for
 * valid input. Callers must prove the whole enclosure rounds identically or use the exact root path;
 * the estimate alone is never a correctly rounded result. Independent calls are reentrant.
 */
unsigned __int128 num_integer_sqrt_quad_estimate(const uint64_t *input);

/**
 * @brief Obtain a cheaper normalised root seed with a conservative sixteen-integer-unit enclosure.
 * @param input Borrowed four-word unsigned magnitude with input[3] >= 2^62, unchanged and never retained.
 * @return Integer seed e satisfying e-16 <= sqrt(input) < e+16. The native kernel uses one extended
 * hardware seed and one exact quotient without correcting the seed to an exact high-word root.
 * The portable backend retains its narrower seed. No allocation, retained storage, errno change or
 * hardware control-state change escapes. Callers must certify final rounding or use an exact fallback;
 * the seed alone is not an accepted floating result. Independent calls are reentrant.
 */
unsigned __int128 num_integer_sqrt_quad_coarse(const uint64_t *input);

/**
 * @brief Obtain the same conservative sixteen-unit root enclosure directly from its sampled prefix.
 * @param low Word one of a normalised four-word unsigned magnitude, passed by value.
 * @param middle Word two of that magnitude, passed by value.
 * @param high Most-significant word, at least 2^62, passed by value.
 * @return Integer e satisfying e-16 <= sqrt(input) < e+16 for every possible omitted low word.
 * This unchecked finite-arithmetic kernel never allocates, changes errno or retains storage. Native
 * and portable implementations share the enclosure and preserve hardware control state; independent
 * calls are reentrant. Final rounding still needs enclosure certification or the exact root fallback.
 */
unsigned __int128 num_integer_sqrt_quad_prefix(uint64_t low, uint64_t middle, uint64_t high);

/**
 * @brief Divide an immutable magnitude exactly by a positive word into caller-owned storage.
 * @param output Disjoint writable span of input->count words, unchanged outside that span; never retained.
 * @param input Borrowed normalised magnitude, unchanged; its sign is ignored.
 * @param divisor Positive exact divisor, passed by value; zero is rejected.
 * @return Significant quotient count, including zero for zero input, or SIZE_MAX with EINVAL/EDOM on
 * invalid input, a zero divisor or inexact division. Output is unspecified on failure. No allocation
 * occurs; powers of two use the shared shift kernel. Independent disjoint calls are reentrant.
 */
size_t num_integer_divide_word(uint64_t *output, const number_integer_view_t *input, uint64_t divisor);

/**
 * @brief Shift an unsigned magnitude right into bounded caller-owned storage and report rounding bits.
 * @param output Writable max(0,input->count-dropped/64) words; NULL allowed for zero capacity. Exact/lower aliases are allowed.
 * @param input Borrowed normalised unsigned magnitude, unchanged for disjoint output; its sign is ignored.
 * @param dropped Number of low bits to remove, including zero and distances beyond the magnitude.
 * @param guard Optional destination for the highest removed bit; false when dropped is zero.
 * @param sticky Optional destination indicating any non-zero bit below the guard bit.
 * @return Significant output count, or SIZE_MAX with EINVAL for invalid arguments. No allocation or storage retention occurs.
 * Output writes remain within the shifted significant span; selected integer shift kernels perform the movement.
 * Independent disjoint calls are reentrant; caller retains ownership of every span and output flag.
 */
size_t num_integer_shift_right_words(uint64_t *output, const number_integer_view_t *input, size_t dropped,
                                      bool *guard, bool *sticky);

/**
 * @brief Move a proved fixed-width unsigned span through the selected bounded right-shift kernel.
 * @param output Writable count words, replaced completely; exact or lower-address aliases are permitted.
 * @param input Borrowed count readable words, unchanged for disjoint output and never retained.
 * @param count Positive span length, established by the caller without a normalisation requirement.
 * @param bits Shift distance from one through 63, established before entry.
 * @return No value. No allocation, validation, errno change or retained storage occurs. The caller has
 * already settled guard/sticky decisions and retains responsibility for any omitted higher neighbour.
 * Partial higher-address overlap is unsupported; independent spans are reentrant.
 */
void num_integer_shift_right_span(uint64_t *output, const uint64_t *input, size_t count, unsigned bits);

/**
 * @brief Shift a prevalidated span left with the selected complete-word kernel and return its carry.
 * @param[out] output Writable count words; may equal input or overlap at a higher word address.
 * @param input Borrowed count readable words, unchanged for disjoint output and never retained.
 * @param count Span length; zero permits NULL pointers and returns zero without access.
 * @param bits Shift distance from one through 63, established by the caller even for an empty span.
 * @return Displaced high bits, right-aligned; no extra word is written. Lower-address overlap is
 * unsupported. No allocation, failure, errno change or retained storage occurs. Large native spans
 * use the loader-selected vector entry; other spans retain the ordinary word kernel. Independent
 * spans are reentrant and the host floating mode is unchanged.
 */
uint64_t num_integer_shift_left_carry(uint64_t *output, const uint64_t *input, size_t count, unsigned bits);

/**
 * @brief Shift a prevalidated unsigned word span left into disjoint caller storage.
 * @param output Writable count + added/64 + (added%64!=0) words, or NULL when count is zero.
 * @param input Borrowed normalised count-word magnitude, unchanged and never retained; NULL for count zero.
 * @param count Readable input word count. A non-zero span has a non-zero highest word.
 * @param added Non-negative exact binary shift. The caller has proved the capacity and byte size addressable.
 * @return Significant output count; zero without accessing either span when count is zero.
 * No allocation, validation, errno change or retained storage occurs for valid arguments. Invalid spans
 * violate this private entry's preconditions; callers needing validation use num_integer_shift_left_words().
 * Independent disjoint spans are reentrant; each written carry stays within the declared capacity.
 */
size_t num_integer_shift_left_span(uint64_t *output, const uint64_t *input, size_t count, size_t added);

/**
 * @brief Shift an unsigned magnitude left directly into bounded disjoint caller storage.
 * @param output Writable input->count + added/64 + (added%64!=0) words; NULL permitted for zero input.
 * @param input Borrowed normalised magnitude, unchanged and never retained; sign is ignored.
 * @param added Non-negative exact binary shift, passed by value.
 * @return Significant output count, or SIZE_MAX with EINVAL/EOVERFLOW for invalid or unaddressable spans.
 * No allocation occurs. Selected integer shift kernels write only within the documented capacity;
 * independently owned input/output spans may be used concurrently.
 */
size_t num_integer_shift_left_words(uint64_t *output, const number_integer_view_t *input, size_t added);

/**
 * @brief Add or subtract signed immutable magnitudes into caller-owned result storage.
 * @param output Disjoint writable span of max(left->count,right->count) + 1 words; never retained.
 * @param left Borrowed normalised signed magnitude, unchanged and not retained.
 * @param right Borrowed normalised signed magnitude, unchanged and not retained.
 * @param subtract True computes left minus right; false computes their sum.
 * @param negative Required result sign destination; zero is always non-negative.
 * @return Significant result count, or SIZE_MAX with errno set for invalid input or size failure.
 * No allocation occurs for valid spans; ordinary integer kernels supply the complete sign/carry policy.
 * Independent disjoint calls are reentrant.
 */
size_t num_integer_sum_words(uint64_t *output, const number_integer_view_t *left,
                             const number_integer_view_t *right, bool subtract, bool *negative);

/**
 * @brief Accumulate a fixed-width unsigned word span through the selected carry/borrow kernel.
 * @param[in,out] value Borrowed count-word accumulator, replaced modulo 2^(64*count).
 * @param right Borrowed count-word addend or subtrahend; may equal value exactly.
 * @param count Readable/writable word count, including any leading zeros; zero permits NULL spans.
 * @param subtract True subtracts right from value; false adds right to value.
 * @return Outgoing carry or borrow, always zero or one. Empty spans return zero without memory access.
 * Callers establish span bounds before this unchecked controlled entry. Partial overlaps are unsupported;
 * no allocation, failure, retained storage or errno change occurs. Independent spans are reentrant.
 */
uint64_t num_integer_accumulate_words(uint64_t *value, const uint64_t *right, size_t count, bool subtract);

/**
 * @brief Add a shifted unsigned span and an equally long unshifted span in one bounded kernel.
 * @param[out] output Disjoint writable count words, replaced modulo 2^(64*count); never retained.
 * @param high Borrowed count-word magnitude to shift left; unchanged, without a normalisation requirement.
 * @param low Borrowed count-word addend; may equal high, but must be disjoint from output; unchanged.
 * @param count Number of words in each span; zero permits NULL pointers.
 * @param bits Left shift from one through 63, including for zero count.
 * @return Most significant displaced word, including the addition carry; zero for empty spans.
 * Callers establish the unchecked span bounds. No allocation, failure or errno change occurs;
 * independent calls are reentrant and all storage remains with the caller.
 */
uint64_t num_integer_add_shifted_words(uint64_t *output, const uint64_t *high, const uint64_t *low,
                                       size_t count, unsigned bits);

/** @brief Fuse a bounded left shift and subtraction while preserving the displaced top word.
 * @param[out] output Disjoint writable count words, fully initialised and never retained.
 * @param high Borrowed count-word shifted operand, unchanged; may equal low.
 * @param low Borrowed count-word unshifted operand, unchanged; may equal high.
 * @param count Span length; zero permits NULL spans and returns zero.
 * @param bits Shift distance from one through 63, established by the caller.
 * @param reverse False computes (high<<bits)-low; true computes low-(high<<bits).
 * @return Most significant word of the complete count+1-word result, modulo 2^(64*(count+1)).
 * No allocation, failure, errno change or retained storage occurs. Input/output overlap is unsupported;
 * independent calls are reentrant. Numerical callers establish the sign before using this unsigned span.
 */
uint64_t num_integer_subtract_shifted_words(uint64_t *output, const uint64_t *high, const uint64_t *low,
                                            size_t count, unsigned bits, bool reverse);


/**
 * @brief Borrow an integer's magnitude without allocating or exposing its concrete control layout.
 * @param number Borrowed pointer to a live or invalid numerical handle, or NULL; never retained or changed.
 * @param view Required output, left unspecified on failure; must remain at its original address while used.
 * @return True for an integer view, false for invalid input or NULL output. Allocates nothing.
 * The words remain valid until the source changes, is destroyed or expires, or until view expires, whichever is first.
 * Do not copy a live view by value: inline words can refer to its native buffer. Concurrent read-only access is safe.
 */
bool num_integer_borrow(const number_t *number, number_integer_view_t *view);

/**
 * @brief Capture two read-only integer views without copying either owning handle.
 * @param left Borrowed pointer to the first live integer; unchanged and never retained.
 * @param right Borrowed pointer to the second live integer; may equal left; unchanged and never retained.
 * @param first Required destination for the first view, distinct from second; never retained.
 * @param second Required destination for the second view, distinct from first; never retained.
 * @return True on success; false for invalid or NULL inputs, NULL or coincident view destinations.
 * Views are unspecified on failure. Each view must stay at its original address and expires when its
 * source changes or is destroyed, or the view itself expires. No allocation occurs; independent reads are safe.
 */
bool num_integer_borrow_pair(const number_t *left, const number_t *right,
                               number_integer_view_t *first, number_integer_view_t *second);

/**
 * @brief Render a borrowed magnitude as independently allocated exact decimal text.
 * @param words Least-significant-first words, readable for count entries; NULL is permitted only for zero count.
 * @param count Readable magnitude length; leading zero words are ignored.
 * @param negative Whether a non-zero value has a leading minus; zero is always "0".
 * @return Owned NUL-terminated text released with free(), or NULL with EINVAL for an invalid span,
 * EOVERFLOW for an unaddressable size or ENOMEM for allocation failure. No input is mutated or retained.
 * @note Shared by primitive and arbitrary-width integer renderers; callers use num_to_c_string().
 * Independent calls are reentrant; the borrowed words must remain unchanged throughout the call.
 */
char *numz_decimal_text(const uint64_t *words, size_t count, bool negative);

/**
 * @brief Render a primitive-sized borrowed magnitude into a caller-owned decimal buffer.
 * @param words Least-significant-first magnitude words, readable for count entries; NULL only for zero count.
 * @param count Word count from zero through two; leading zero words are ignored.
 * @param negative Whether a non-zero value takes a leading minus; zero remains unsigned.
 * @param[out] output Required writable buffer of at least 42 bytes; must not overlap input words.
 * @return Byte length excluding NUL on success, or -1 with EINVAL for invalid arguments, preserving output.
 * Uses the shared native chunk renderer without allocation or precision loss. Borrowed input is unchanged
 * and never retained; independently stored input/output permit concurrent calls. Public users use num_to_string().
 */
int numz_decimal_buffer(const uint64_t *words, size_t count, bool negative, char output[42]);

/**
 * @brief Evaluate the full Jacobi policy when native unsigned capture is unsuitable.
 * @param numerator Borrowed integer, unchanged and not retained; invalid handles are rejected.
 * @param denominator Borrowed positive odd integer, unchanged and not retained.
 * @return Minus one, zero or one; zero with EINVAL for invalid handles, EDOM for a bad denominator,
 * or the ordinary allocation/size error for scratch failure. Numerical zero is also a valid result.
 * Wide and signed inputs retain the shared reciprocity kernels. No state escapes; calls are reentrant.
 */
int num_jacobi_fallback(number_t numerator, number_t denominator);

/**
 * @brief Evaluate the full Kronecker policy for signed, even or wide input magnitudes.
 * @param numerator Borrowed integer, unchanged and not retained; invalid handles are rejected.
 * @param denominator Borrowed arbitrary integer, including zero or negative values; never retained.
 * @return Minus one, zero or one; zero with EINVAL for invalid handles, or the ordinary allocation/size
 * error for scratch failure. Numerical zero remains a valid result and denominator zero keeps its
 * general Kronecker definition. Scratch is released before return; independent calls are reentrant.
 */
int num_kronecker_fallback(number_t numerator, number_t denominator);

/**
 * @brief Divide two captured integer handles exactly using borrowed cancellation scratch.
 * @param dividend Borrowed live integer, unchanged and not retained.
 * @param divisor Borrowed live non-zero integer, unchanged and not retained.
 * @return Independently owned exact quotient, released with num_destroy(); invalid for bad input
 * (EINVAL), zero divisor or non-zero remainder (EDOM), allocation or storage overflow. No state is
 * retained and independent calls are reentrant. Ordinary temporary-scope ownership applies.
 */
number_t numz_divexact_checked_owned(number_t dividend, number_t divisor);

/**
 * @brief Divide validated heap integers without constructing intermediate borrowed-view objects.
 * @param dividend Borrowed normalised non-zero heap integer, at least three words longer than divisor.
 * @param divisor Borrowed normalised non-zero heap integer, unchanged and never retained.
 * @return Independently owned exact quotient released with num_destroy(), or invalid for inexact division
 * (EDOM), allocation or size failure. Unpublished failed owners are released; ordinary temporary-scope
 * registration applies. Both handles must remain live throughout the call; independent reads are reentrant.
 */
number_t numz_divexact_heap_owned(number_t dividend, number_t divisor);

/**
 * @brief Divide two already validated non-zero borrowed integer views with checked multiword scratch.
 * @param left Borrowed normalised dividend view with more than two words, unchanged and never retained.
 * @param right Borrowed non-zero normalised divisor view with no more words than left, unchanged and never retained.
 * @return Independent exact quotient released with num_destroy(), or invalid for inexact division (EDOM),
 * allocation failure or size overflow. Both views and their words must remain live throughout the call.
 * No scratch escapes; ordinary temporary-scope registration applies and independent reads are reentrant.
 */
number_t numz_divexact_wide_views(const number_integer_view_t *left, const number_integer_view_t *right);

/**
 * @brief Fill borrowed output with a checked non-zero exact quotient, retaining no numerical owner.
 * @param[out] output Disjoint storage for left->count - right->count + 2 words; unspecified on failure.
 * @param left Borrowed normalised non-zero dividend view with more than two words, unchanged.
 * @param right Borrowed normalised non-zero divisor view, no longer than left and unchanged.
 * @return Positive significant quotient count, or zero for inexact division (EDOM), allocation or size failure.
 * All views and spans remain live throughout the call. Scratch is released before return and no input or
 * output address is retained; independent disjoint outputs may be filled concurrently.
 */
size_t numz_divexact_words(uint64_t *output, const number_integer_view_t *left,
                           const number_integer_view_t *right);

/**
 * @brief Fill the only persistent quotient owner after its minimum width has been proved.
 * @param left Borrowed normalised non-zero dividend view, at least three words longer than right; unchanged.
 * @param right Borrowed normalised non-zero divisor view; unchanged and not retained.
 * @return Independent exact arbitrary-width integer released with num_destroy(), or invalid for inexact
 * division (EDOM), allocation or size failure. Unpublished failed owners are released. Ordinary temporary
 * scopes are retained; all views expire with their sources and independent calls are reentrant.
 */
number_t numz_divexact_span_owned(const number_integer_view_t *left, const number_integer_view_t *right);

/**
 * @brief Preserve the complete C construction and scratch policy behind bounded native exact quotients.
 * @param left Borrowed non-zero normalised dividend view, at least three words longer than right; unchanged.
 * @param right Borrowed non-zero normalised divisor view; unchanged and not retained.
 * @return Independent exact quotient released with num_destroy(), or invalid for inexact division (EDOM),
 * allocation or size failure. Active temporary scopes retain their complete registration and failure policy;
 * no scratch escapes and independent calls are reentrant.
 */
number_t numz_divexact_span_owned_fallback(const number_integer_view_t *left,
                                           const number_integer_view_t *right);

/**
 * @brief Divide bounded normalised magnitudes directly into independent owning results.
 * @param left Borrowed non-zero normalised dividend of at most 32 words; unchanged and not retained.
 * @param right Borrowed divisor of at least three words, at least three words shorter than left, with its
 * highest word's top bit set; unchanged and not retained. Both views remain live throughout the call.
 * @param rounding Valid truncation, floor or ceiling rule for the signed quotient.
 * @param[out] quotient Required cleared destination, distinct from remainder and from both inputs.
 * @param[out] remainder Required cleared destination for the corresponding signed remainder.
 * @return True on success, or false on allocation failure with both destinations still cleared. Release
 * successful results with num_destroy(). Ordinary temporary scopes apply; no scratch or input is retained.
 * Independent operands and destinations permit concurrent calls; public users call num_divmod_round().
 */
bool numz_divmod_normalised_owned(const number_integer_view_t *left, const number_integer_view_t *right,
                                    number_round_t rounding, number_t *quotient, number_t *remainder);

/**
 * @brief Apply the complete owning integer-division policy outside the native construction domain.
 * @param dividend Borrowed exact integer, unchanged and never retained.
 * @param divisor Borrowed non-zero exact integer, unchanged and never retained.
 * @param rounding Truncation, floor or ceiling rule; other values are rejected.
 * @param[in,out] quotient Required cleared or independently owning destination, distinct from remainder.
 * @param[in,out] remainder Required cleared or independently owning destination; input aliases are permitted.
 * @return Zero on success, replacing both destinations with independent num_destroy() owners, or minus one
 * on invalid input, allocation or size failure with both destinations unchanged. Temporary scopes retain
 * their registration rules. No borrowed storage escapes; disjoint calls permit concurrent use.
 * Public callers use num_divmod_round(); the native entry uses this complete fallback for unsupported shapes.
 */
int num_divmod_round_fallback(number_t dividend, number_t divisor, number_round_t rounding,
                                number_t *quotient, number_t *remainder);

/**
 * @brief Check two live, distinct output handles for shared owning storage.
 * @param left Required live output handle, unchanged and never retained.
 * @param right Required live output handle at a different address, unchanged and never retained.
 * @return True for independent numerical lifetimes or shared immortal constants; false for shared
 * heap storage. Does not allocate, alter errno or change precision. The caller has already ruled
 * out NULL pointers, cleared handles and identical addresses; shared mutation requires serialisation.
 */
bool num_integer_live_distinct(const number_t *left, const number_t *right);

/**
 * @brief Validate independent owning destinations before a multi-output transaction.
 * @param left First live or cleared output handle, not modified.
 * @param right Second live or cleared output handle, not modified.
 * @return True for non-NULL, distinct owners without shared heap storage; false otherwise. No allocation.
 */
static inline bool num_integer_distinct_outputs(const number_t *left, const number_t *right) {
    return left && right && left != right && (!left->storage[2] || !right->storage[2] || num_integer_live_distinct(left, right));
}

/**
 * @brief Construct an owned integer from a borrowed magnitude span.
 * @param words Least-significant-first words, readable for count entries; NULL only for zero count.
 * @param count Magnitude span length; leading zero words are discarded.
 * @param negative Sign of a non-zero result; zero remains unsigned.
 * @return Independently owned integer, or invalid on input/allocation failure; release with num_destroy().
 */
number_t num_integer_from_words(const uint64_t *words, size_t count, bool negative);

/**
 * @brief Construct an owned integer from a native two-word magnitude.
 * @param magnitude Exact unsigned magnitude, captured without retaining storage.
 * @param negative Whether a non-zero result is negative.
 * @return Owned integer, or invalid on allocation failure; release with num_destroy().
 */
number_t num_integer_from_u128(unsigned __int128 magnitude, bool negative);

/**
 * @brief Capture a native magnitude whose requested result sign is already known to be negative.
 * @param magnitude Exact unsigned magnitude, captured by value; zero still becomes canonical unsigned zero.
 * @return Independent exact integer, or invalid on allocation failure. Release with num_destroy().
 * Shares the ordinary canonical width, promotion and temporary-scope policy without repeating sign selection.
 * No input storage is retained; independent calls are reentrant.
 */
number_t num_integer_from_negative_u128(unsigned __int128 magnitude);

/**
 * @brief Capture a proved non-negative native word without two-word sign or allocation planning.
 * @param magnitude Exact unsigned word, captured by value without retaining storage.
 * @return Independent primitive integer in its canonical unsigned width. Cannot fail or allocate;
 * ordinary num_destroy() is permitted. No state is retained, and calls are reentrant.
 */
number_t num_integer_from_u64(uint64_t magnitude);

/**
 * @brief Multiply two full two-word native magnitudes directly into independently owned integer storage.
 * @param left Unsigned magnitude with a non-zero upper 64-bit word, captured by value.
 * @param right Unsigned magnitude with a non-zero upper 64-bit word, captured by value.
 * @param negative Whether the non-zero product is negative.
 * @return Owned exact product, released with num_destroy(), or invalid on allocation failure.
 * The proved wide result bypasses primitive overflow retries. No input storage is retained;
 * ordinary temporary-scope ownership applies and independent calls may run concurrently.
 */
number_t numz_product_u128_owned(unsigned __int128 left, unsigned __int128 right, bool negative);

/**
 * @brief Form one exact integer product and signed accumulation in its final owning span.
 * @param accumulator Borrowed validated integer handle, unchanged and never retained.
 * @param left Borrowed validated integer factor, unchanged; may alias either other handle.
 * @param right Borrowed validated integer factor with the same lifetime requirements.
 * @param subtract Subtract the product from accumulator when true; otherwise add it.
 * @param[out] result Required fresh destination, assigned only on acceptance or failure.
 * @return One for an independent num_destroy() result, zero for narrow operands left to primitive
 * arithmetic with result unchanged, or minus one with ENOMEM/EOVERFLOW and an invalid result.
 * Exact cancellation may compact the result. Current-scope ownership is observed; independent
 * immutable operands are reentrant, and precision defaults and the host mode remain unchanged.
 */
int numz_accumulate_owned(const number_t *accumulator, const number_t *left, const number_t *right,
                           bool subtract, number_t *result);

/**
 * @brief Shift a borrowed integer directly into independently owned result storage.
 * @param number Borrowed valid integer, unchanged and not retained.
 * @param distance Non-negative number of binary places, including the magnitude of LONG_MIN.
 * @param left True multiplies by a power of two; false divides and rounds towards minus infinity.
 * @return Owned exact result, released with num_destroy(); invalid for invalid input, overflow or allocation failure.
 * Temporary-scope ownership follows the ordinary constructors. Concurrent read-only calls are independent.
 */
number_t numz_shift_owned(number_t number, unsigned long distance, bool left);

/**
 * @brief Shift a non-zero native magnitude whose exact result exceeds 128 bits directly into its final owner.
 * @param magnitude Non-zero magnitude already decoded by its concrete primitive method; captured by value.
 * @param distance Non-negative shift distance, proved to produce more than 128 significant result bits.
 * @param negative Whether the resulting non-zero integer is negative.
 * @return Independently owned exact integer, released with num_destroy(), or invalid on allocation or size failure
 * (EOVERFLOW). No input storage is retained. Ordinary temporary-scope and independent-call rules apply.
 */
number_t numz_shift_promoted(unsigned __int128 magnitude, unsigned long distance, bool negative);

/**
 * @brief Change one bit of an integer's infinite two's-complement sequence directly in its final owner.
 * @param number Borrowed live integer, unchanged and not retained; invalid input returns invalid.
 * @param bit_index Non-negative bit position, without fixed-width truncation.
 * @param set True sets the selected bit; false clears it, including negative sign-extension bits.
 * @return Independent exact result released with num_destroy(), or invalid on allocation/size failure.
 * Unchanged values are independently cloned. Ordinary temporary-scope ownership applies; calls are reentrant.
 */
number_t numz_change_bit_owned(number_t number, size_t bit_index, bool set);

/**
 * @brief Toggle one bit of an integer's infinite two's-complement sequence into an independent owner.
 * @param number Borrowed live integer, unchanged and not retained.
 * @param bit_index Non-negative bit position, without fixed-width truncation.
 * @return Owned exact result, released with num_destroy(), or invalid on invalid input, allocation failure
 * or size overflow. Ordinary temporary-scope ownership applies; independent calls are reentrant.
 */
number_t numz_toggle_bit_owned(number_t number, size_t bit_index);

/**
 * @brief Reduce borrowed integer magnitudes directly to their unique non-negative residue.
 * @param number Borrowed valid integer, unchanged and not retained.
 * @param modulus Borrowed valid integer; its absolute value defines the modulus and must be non-zero.
 * @return Independently owned exact residue released with num_destroy(), or invalid on allocation/size failure.
 * Zero modulus sets errno to EDOM. No quotient owner is constructed; ordinary temporary-scope ownership applies.
 * Read-only inputs may be shared between independent concurrent calls.
 */
number_t numz_mod_owned(number_t number, number_t modulus);

/**
 * @brief Compute the non-negative LCM directly when either magnitude fits one or both fit two words.
 * @param left Borrowed valid integer, unchanged and not retained.
 * @param right Borrowed valid integer, unchanged and permitted to equal left.
 * @return Independently owned exact LCM, released with num_destroy(), or invalid on allocation/size failure.
 * A zero operand gives zero. Wider pairs retain the general exact divide-before-multiply path.
 * Ordinary temporary-scope ownership applies; independent read-only inputs may be shared concurrently.
 */
number_t numz_lcm_owned(number_t left, number_t right);

/**
 * @brief Extract a small unsigned magnitude without narrowing a larger integer.
 * @param number Borrowed integer, not changed or retained.
 * @param[out] magnitude Required destination, written only on success.
 * @return True for a valid magnitude of at most 128 bits; false preserves output otherwise. Allocates nothing.
 */
bool num_integer_u128(number_t number, unsigned __int128 *magnitude);

/**
 * @brief Replace an owning value only after a newly computed result succeeds.
 * @param[in,out] destination Required owning destination, live or cleared.
 * @param value Newly owned result, consumed on success and released on failure.
 * @return True on success; false preserves destination for an invalid result or NULL destination.
 */
bool num_integer_take(number_t *destination, number_t value);
