/**
 * @file number_real.h
 * @brief Controlled owning real-value union for numz, numq and numf components.
 *
 * The real implementation, complex implementation and focused tests share this opaque by-value handle.
 * Its private representation admits primitive/arbitrary integers, exact fractions and classified floats, never
 * a complex value. Numc embeds two handles directly. Component storage and tags remain private; ordinary
 * numerical callers continue to use number-t.h. Assignment is a shallow alias: clone before owning twice.
 *
 * This interface is private to Number and its own verification clients. Other modules use
 * number-t.h or the controlled Number facades in src/internal/.
 *
 */
#pragma once
#if !defined(MARS_NUMBER_REAL_INTERNAL_ACCESS) && \
    (!defined(__INTELLISENSE__) || !defined(__INCLUDE_LEVEL__) || __INCLUDE_LEVEL__ > 0)
#error "Define MARS_NUMBER_REAL_INTERNAL_ACCESS immediately before this header"
#endif

#include "number-t.h"

/** @brief Private classified floating owner, declared without exposing its representation. */
typedef struct _numf_t numf_t;

/** @brief Read-only finite dyadic view, defined by number_float.h. */
typedef struct _numf_view_t numf_view_t;

/** @brief Semantic classified floating recipe, defined by number_float.h. */
typedef struct _numf_literal_t numf_literal_t;

/** @brief Owning real-only value; release with numr_destroy(), never inspect its opaque words. */
typedef struct _numr_t {
    uintptr_t storage[3]; /**< Opaque real storage; zero initialisation denotes an invalid handle. */
} numr_t;

/** @brief Concrete real storage categories; complex storage is deliberately absent. */
typedef enum _numr_kind_t {
    NUMR_INVALID, /**< Cleared or unavailable real value. */
    NUMR_INTEGER, /**< Exact primitive or arbitrary-width integer storage. */
    NUMR_RATIONAL, /**< Exact canonical fractional storage. */
    NUMR_FLOAT, /**< Classified floating storage with an independent precision policy. */
    NUMR_KIND_COUNT /**< Exclusive bound for real policy indexing. */
} numr_kind_t;

/**
 * @brief Inspect an embedded real component's presentation without exporting or copying it.
 * @param value Borrowed live or cleared component, unchanged and never retained; NULL is accepted.
 * @return Exact or floating for a live component, otherwise inherit. Explicit component policy is
 * independent of numerical storage. Allocates nothing, preserves errno/defaults and is reentrant.
 */
num_display_t numr_display_kind(const numr_t *value);

/**
 * @brief Attach a presentation policy to a returned real-only handle without changing its value.
 * @param value Owning or borrowed component alias; numerical storage and its lifetime are unchanged.
 * @param display Exact or floating; other policies leave the alias unchanged.
 * @return The same ownership carrying the requested policy, or the unchanged invalid handle. Allocates
 * no numerical storage and preserves errno/defaults; do not destroy both aliases. Independent calls
 * are reentrant and shared numerical payloads remain untouched.
 */
numr_t numr_with_display(numr_t value, num_display_t display);

/** @brief Arithmetic columns shared by real-only values and the containing complex layer. */
typedef enum _numr_operation_t {
    NUMR_ADD, /**< Addition. */
    NUMR_SUBTRACT, /**< Subtraction of the right operand. */
    NUMR_MULTIPLY, /**< Multiplication. */
    NUMR_DIVIDE, /**< Division by a non-zero right operand. */
    NUMR_OPERATION_COUNT /**< Exclusive operation-column bound. */
} numr_operation_t;

/**
 * @brief Clone an exact integer or fraction into independently owned real storage.
 * @param value Borrowed live exact real number value, unchanged and never retained.
 * @return Real owner released with numr_destroy(), or invalid with EINVAL/ENOMEM/EOVERFLOW.
 * Integer primitives remain inline. Heap storage is detached from temporary number scopes and lives
 * until the real owner is destroyed; independent immutable calls are reentrant.
 */
numr_t numr_from_exact(number_t value);

/**
 * @brief Clone a floating value into real storage, retaining shared named identities and special classes.
 * @param value Borrowed floating owner, unchanged and never retained; NULL is invalid.
 * @return Real owner released with numr_destroy(), or invalid with EINVAL/ENOMEM/EOVERFLOW.
 * No source digits or signed zero are changed. Ordinary storage is independent; immortal descriptors
 * remain shared without reference counting and follow default precision. Immutable calls are reentrant.
 */
numr_t numr_from_float(const numf_t *value);

/**
 * @brief Transfer a floating value into a real handle, persisting temporary storage when necessary.
 * @param value Required address of a uniquely owned floating value; set to NULL on success.
 * @return Real owner released with numr_destroy(), or invalid with EINVAL/ENOMEM, preserving value on failure.
 * Persistent owners move without allocation or numerical copying. Automatic temporaries acquire independent
 * storage before transfer. No borrowed alias may subsequently release the transferred owner; independent
 * transfers are reentrant.
 */
numr_t numr_take_float(numf_t **value);

/**
 * @brief Initialise two real handles for validated floating components already embedded in their parent.
 * @param real Parent-owned real component, non-NULL and already committed to persistent embedded storage.
 * @param imaginary Parent-owned imaginary component with the same lifetime requirements.
 * @param[out] real_handle Required uninitialised destination within the owning parent.
 * @param[out] imaginary_handle Required distinct uninitialised destination within the same parent.
 * @return Nothing; all arguments and embedded lifetimes are established by the parent's allocator.
 * No component is copied, allocated, escaped or registered with a temporary scope. The parent retains
 * both handles until its release; clone a component before exporting it. No input metadata, precision
 * default, errno or host mode changes occur. Independent parent initialisations are reentrant.
 */
void numr_embed_float_pair(numf_t *real, numf_t *imaginary, numr_t *real_handle, numr_t *imaginary_handle);

/**
 * @brief Initialise two inline floating components from validated finite discrete recipes.
 * @param real Borrowed finite zero, one or two recipe, unchanged and never retained.
 * @param imaginary Borrowed finite zero, one or two recipe with independent sign, including signed zero.
 * @param precision Required supported non-zero bit budget at most 65536 on a 64-bit uintptr_t target.
 * @param[out] real_handle Required fresh real destination; must not contain an existing owner.
 * @param[out] imaginary_handle Required distinct fresh imaginary destination.
 * @return Nothing. The caller must establish every stated recipe and target precondition first.
 * The resulting components own no allocation; release through numr_destroy(). No source lifetime is
 * retained, allocation can fail nowhere, defaults and errno remain unchanged, and calls are reentrant.
 */
void numr_embed_literal_pair(const numf_literal_t *real, const numf_literal_t *imaginary, size_t precision,
                              numr_t *real_handle, numr_t *imaginary_handle);

/**
 * @brief Initialise two parent-embedded floating handles with independent presentation policies.
 * @param real Parent-owned real component, non-NULL and committed to persistent embedded storage.
 * @param imaginary Parent-owned imaginary component with the same established parent lifetime.
 * @param real_display Required exact or floating presentation preference for the real coordinate.
 * @param imaginary_display Required exact or floating preference for the imaginary coordinate.
 * @param[out] real_handle Required uninitialised destination within the owning parent.
 * @param[out] imaginary_handle Required distinct uninitialised destination within the same parent.
 * @return Nothing; the parent allocator validates all arguments and owns both component lifetimes.
 * Initialisation allocates nothing and does not alter numerical digits, source metadata, errno, defaults
 * or the host mode. The handles must not release their embedded components separately; clone before
 * exporting an independent owner. Calls initialising separate parents are reentrant.
 */
void numr_embed_presented_pair(numf_t *real, numf_t *imaginary, num_display_t real_display,
                               num_display_t imaginary_display, numr_t *real_handle, numr_t *imaginary_handle);

/**
 * @brief Allocate a parent beginning with two independently cloned floating real handles.
 * @param prefix Required parent byte size, at least twice sizeof(numr_t); its first two handles are initialised.
 * Remaining prefix bytes belong to the caller and remain uninitialised; embedded floating storage follows it.
 * @param real Borrowed first real-only component, unchanged and never retained unless genuinely immortal.
 * @param imaginary Borrowed second real-only component with the same ownership rules.
 * @param signs Bit zero reverses the real sign and bit one reverses the imaginary sign; zero clones
 * both signs unchanged. A non-zero mask declines named components without materialising them.
 * @param[out] parent Required destination, written only on success with the independently allocated parent.
 * @return One for plain embedded success, two when embedded components own auxiliary caches,
 * zero when either component is not floating or a requested sign change involves a named value,
 * or minus one with EINVAL/ENOMEM/EOVERFLOW.
 * On return two destroy the two component handles before num_owned_release() of the parent; on return one no
 * component release is needed. Ordinary digits, named identities, independent precision,
 * presentation and zero signs survive apart from requested reversal. Defaults and host mode are unchanged;
 * calls are reentrant.
 */
int numr_allocate_cloned_float_pair(size_t prefix, const numr_t *real, const numr_t *imaginary,
                                     unsigned signs, void **parent);

/**
 * @brief Clone one real value, sharing only immortal constant storage.
 * @param value Borrowed valid real handle, unchanged and never retained; NULL is invalid.
 * @return Independent real owner released with numr_destroy(), or invalid with EINVAL/ENOMEM/EOVERFLOW.
 * Exactness, float precision and signed zero survive. The clone outlives all source temporary scopes.
 */
numr_t numr_clone(const numr_t *value);

/**
 * @brief Release an owned real value and clear its handle.
 * @param value Owning handle to consume, or NULL; cleared handles are harmless.
 * @return Nothing. Every borrowed view expires; shallow aliases must not be destroyed independently.
 * Independently owned values may be released concurrently.
 */
void numr_destroy(numr_t *value);

/**
 * @brief Query real storage without allocating or exposing its tag representation.
 * @param value Borrowed handle or NULL, unchanged and never retained.
 * @return Its category, or NUMR_INVALID for NULL/cleared values; immutable concurrent reads are safe.
 */
numr_kind_t numr_kind(const numr_t *value);

/**
 * @brief Inspect mathematical sign, treating either signed zero as numerical zero.
 * @param value Borrowed handle or NULL, unchanged and never retained.
 * @return Minus one, zero or one; zero also denotes invalid input. No allocation occurs.
 */
int numr_sign(const numr_t *value);

/**
 * @brief Inspect the sign bit, including a retained negative floating zero.
 * @param value Borrowed handle or NULL, unchanged and never retained.
 * @return True for negative storage, false for non-negative or invalid storage; allocates nothing.
 */
bool numr_signbit(const numr_t *value);

/**
 * @brief Query whether a valid real value is numerical zero.
 * @param value Borrowed handle or NULL, unchanged and never retained.
 * @return True for either signed zero, false for invalid or non-zero input; allocates nothing.
 */
bool numr_is_zero(const numr_t *value);

/**
 * @brief Test mathematical integrality independently of a real component's storage category.
 * @param value Borrowed real handle or NULL, unchanged and never retained.
 * @return True for exact integers and integral ordinary dyadics, including either floating zero;
 * false for canonical proper fractions, non-integral named constants and invalid inputs. Named
 * constants keep their identity even if a low-precision snapshot happens to round to an integer.
 * No materialisation, allocation, ownership transfer or errno/default change occurs. Immutable calls
 * are reentrant and any borrowed digits remain within the source lifetime.
 */
bool numr_is_integer(const numr_t *value);

/**
 * @brief Query stored floating precision without assigning a finite budget to exact values.
 * @param value Borrowed handle or NULL, unchanged and never retained.
 * @return Stored binary bits for floats, zero for exact or invalid values; allocates nothing.
 */
size_t numr_precision(const numr_t *value);

/**
 * @brief Read a pair's maximum floating precision while exact components contribute zero.
 * @param real Borrowed real-only component or NULL, unchanged and never retained.
 * @param imaginary Borrowed real-only component or NULL, unchanged and never retained.
 * @return Maximum component precision, or zero for two exact/invalid components. Immortal floats follow
 * the current default. No allocation, numerical rounding, errno or host-mode change occurs; queries are reentrant.
 */
size_t numr_pair_precision(const numr_t *real, const numr_t *imaginary);

/**
 * @brief Borrow a non-finite floating real component on an exact or floating zero imaginary axis.
 * @param real Borrowed real-only source, unchanged and never retained.
 * @param imaginary Borrowed real-only imaginary source, unchanged and never retained.
 * @param[out] literal Required classification/sign destination, changed only on successful axis admission.
 * @param[out] imaginary_negative Required imaginary-zero sign destination, changed only on success.
 * @return Borrowed non-finite floating real source, or NULL for all other inputs. The view expires with
 * its owner. No cache generation, allocation, precision-default, errno or host-mode change occurs;
 * immutable queries with disjoint outputs are reentrant.
 */
const numf_t *numr_nonfinite_axis(const numr_t *real, const numr_t *imaginary,
                                  numf_literal_t *literal, bool *imaginary_negative);

/**
 * @brief Query whether a real component is an immutable, precision-growing named constant.
 * @param value Borrowed real handle or NULL, unchanged and never retained.
 * @return True only for a named finite descriptor, false for ordinary finite/exact or invalid values.
 * No materialisation, allocation or ownership change occurs. Independent immutable queries are reentrant.
 */
bool numr_is_named(const numr_t *value);

/**
 * @brief Clone a real value, rounding only floating storage to the requested precision.
 * @param value Borrowed valid real handle, unchanged and never retained.
 * @param precision Valid non-zero significant binary precision; exact values retain every digit.
 * @return Independent owner released with numr_destroy(), or invalid with EINVAL/ENOMEM/EOVERFLOW.
 * Increasing precision never invents discarded information. Failure preserves the source.
 */
numr_t numr_with_precision(const numr_t *value, size_t precision);

/**
 * @brief Negate a real value while preserving its concrete exact or floating storage category.
 * @param value Borrowed valid handle, unchanged and never retained.
 * @return Independent owner released with numr_destroy(), or invalid with EINVAL/ENOMEM/EOVERFLOW.
 * Floating zero changes sign; exact zero remains unsigned. Independent calls are reentrant.
 */
numr_t numr_neg(const numr_t *value);

/**
 * @brief Reverse the sign of a uniquely owned real component without copying ordinary finite digits.
 * @param[in,out] value Required live owning real handle; borrowed/shallow aliases must not be supplied.
 * @return True after replacement, false with EINVAL/ENOMEM/EOVERFLOW, leaving value unchanged.
 * Ordinary and embedded floating owners change in place. Exact values and shared named descriptors
 * obtain an independent signed replacement before the previous owner is released. Zero signs reverse.
 * The source must belong to the calling thread; separate unique owners permit concurrent calls.
 */
bool numr_negate_owned(numr_t *value);

/**
 * @brief Copy an exact real value into ordinary number ownership for inspection or arithmetic.
 * @param value Borrowed integer/fraction real handle, unchanged and never retained.
 * @return Independent exact number value released with num_destroy(), or invalid with EINVAL/ENOMEM/EOVERFLOW.
 * Floats are rejected. The result follows ordinary number temporary-scope rules.
 */
number_t numr_exact_copy(const numr_t *value);

/**
 * @brief Borrow a real component as a public-shaped numerical handle without copying or adopting it.
 * @param value Borrowed live real component, unchanged and never retained; NULL gives an invalid handle.
 * @return Read-only shallow handle expiring with value, or invalid for a cleared component. Never mutate,
 * destroy, register, detach or transfer this borrowed handle; clone it before taking ownership.
 * Exact values retain their representation and finite values retain their stored/named precision policy.
 * No allocation, constant materialisation or errno change occurs; immutable calls are reentrant.
 */
number_t numr_borrow_number(const numr_t *value);

/**
 * @brief Convert a real value to an independently owned float with one final finite rounding.
 * @param value Borrowed valid real handle, unchanged and never retained.
 * @param precision Valid non-zero significant binary precision.
 * @return Finite owner released with numf_free(), or NULL with EINVAL/ENOMEM/EOVERFLOW.
 * Exact rational components are not rounded before division. Existing floats preserve their source value
 * when the budget grows; independent immutable calls are reentrant.
 */
numf_t *numr_float_copy(const numr_t *value, size_t precision);

/**
 * @brief Capture one minus an original real-only value without erasing a small complementary distance.
 * @param value Borrowed live real-only operand, unchanged and never retained.
 * @param precision Valid requested significant binary budget for the final captured difference.
 * @return Independent numf_free() owner, or NULL with EINVAL/ENOMEM/EOVERFLOW/ERANGE. Exact operands
 * are subtracted before capture; ordinary floats lend every original bit to the mixed arithmetic
 * kernel instead of being rounded first. Named operands regenerate and classified values follow
 * ordinary subtraction rules. Defaults and host mode remain unchanged; work follows the current
 * workspace and must be captured or escaped before expiry. Independent immutable calls are reentrant.
 */
numf_t *numr_complement_work(const numr_t *value, size_t precision);

/**
 * @brief Acquire a read-only floating operand, borrowing every stored bit of ordinary finite inputs.
 * @param[in] value Borrowed valid real handle, unchanged and never retained.
 * @param precision Valid significant binary working precision.
 * @param[out] owned Required destination, set to NULL for a borrowed operand or an independently owned
 * conversion otherwise. Release a non-NULL destination with numf_free() after using the returned operand.
 * @return Read-only finite operand or NULL with EINVAL/ENOMEM/EOVERFLOW. A borrowed operand expires
 * with value; an owned conversion expires with owned. Exact inputs and named constants share the
 * normal rounding and precision-growth policy. Ordinary inputs are never pre-rounded to the working
 * budget; the consuming arithmetic operation rounds its own result. No borrowed value may be mutated or released.
 * Immutable sources and separate owned destinations permit concurrent calls.
 */
const numf_t *numr_float_operand(const numr_t *value, size_t precision, numf_t **owned);

/**
 * @brief Borrow any floating representation without materialising or assuming ordinary trailing storage.
 * @param value Borrowed live real handle or NULL, unchanged and never retained.
 * @return Borrowed floating representation, or NULL for exact/invalid storage. The result may be a
 * shorter permanent descriptor or a named snapshot; use numf-aware queries and factories, never copy
 * its representation or assume it has significand words. The pointer expires with value unless its
 * descriptor is permanent. No allocation, precision, cache, errno or host-mode change occurs; no
 * ownership transfers, and immutable calls are reentrant. Numerical consumers use numr_float_operand().
 */
const numf_t *numr_float_borrow(const numr_t *value);

/**
 * @brief Inspect an ordinary floating component without materialising exact or named storage.
 * @param value Borrowed real handle or NULL, unchanged and never retained.
 * @return Borrowed classified owner for ordinary floating storage, otherwise NULL without changing errno.
 * The result expires with value and must not be modified or released. No allocation, precision change
 * or ownership transfer occurs. Named snapshots are excluded as well as immortal descriptors.
 * Separate immutable calls are reentrant; exact and named consumers use numr_float_operand().
 */
const numf_t *numr_ordinary_float_borrow(const numr_t *value);

/**
 * @brief Borrow an ordinary finite floating view directly from its real envelope.
 * @param value Borrowed live real handle or NULL, unchanged and never retained.
 * @param[out] view Required fresh destination, assigned only on acceptance.
 * @return True for ordinary finite floating storage; false for exact, named or classified storage.
 * The view expires with value; no source bytes escape as an owner. Allocation, errno, numerical defaults
 * and host mode are unchanged. Independent immutable calls are reentrant.
 */
bool numr_borrow_ordinary_view(const numr_t *value, numf_view_t *view);

/**
 * @brief Borrow the ordinary floating coordinates of two Cartesian real pairs together.
 * @param ar Borrowed first real coordinate, unchanged and never retained.
 * @param ai Borrowed first imaginary coordinate with the same lifetime requirements.
 * @param br Borrowed second real coordinate; may equal either preceding source.
 * @param bi Borrowed second imaginary coordinate; may alias any other source.
 * @param[out] views Required four-element destination in ar, ai, br, bi order; unspecified on decline.
 * @return True for four complete ordinary finite views, otherwise false without allocation or
 * materialisation. Borrowed words expire with their source envelopes; keep those envelopes live
 * and unchanged throughout use. Defaults, errno and host mode are unchanged; independent calls are reentrant.
 */
bool numr_borrow_binary_float_views(const numr_t *ar, const numr_t *ai, const numr_t *br, const numr_t *bi,
                                     numf_view_t *views);

/**
 * @brief Read numerical class without treating a permanent non-finite descriptor as finite storage.
 * @param value Borrowed valid real handle or NULL, unchanged and never retained.
 * @return Classification flags matching number_float.h: zero for finite exact or floating
 * values, one for infinity, two for NaN, or four for NULL. Regenerating finite identities need no
 * materialisation. The call allocates nothing, preserves errno/defaults/host mode and transfers no
 * ownership; immutable calls are reentrant. A non-NULL handle must remain valid throughout the query.
 */
unsigned numr_classification(const numr_t *value);

/**
 * @brief Capture an original real component exactly when it is a bounded unnamed dyadic.
 * @param value Required borrowed valid real handle, unchanged and never retained. Named floats decline.
 * @param maximum_bits Non-zero limit on an ordinary stored significand or an exact numerator's bit length.
 * Exact fractions must have a power-of-two denominator; their reduced original numerator is inspected.
 * @param[out] result Required destination assigned an independent numf_free() owner only on success.
 * @return One for an exact capture, zero for non-dyadic/named/oversized inputs, or minus one with
 * EINVAL/ENOMEM/EOVERFLOW or an underlying conversion error. Zero is admitted with its original floating
 * sign; exact zero is positive. Decline and failure leave result unchanged. No working-precision capture
 * is treated as evidence about the original source. Sources/defaults remain unchanged; immutable calls
 * and disjoint destinations are reentrant. Temporary exact handles are released before returning.
 */
int numr_capture_dyadic(const numr_t *value, size_t maximum_bits, numf_t **result);

/**
 * @brief Borrow immutable floating digits from a real component without exposing its owner layout.
 * @param value Borrowed floating real handle, unchanged and never retained.
 * @param view Required destination defined by number_float.h; its digits borrow the real owner.
 * @return True on success, false with EINVAL for non-floating/invalid inputs. The view expires when
 * its real owner is destroyed. Ordinary inputs allocate nothing; named snapshots may materialise or
 * grow their shared generation and fail with errno set. No ownership transfer or default change occurs.
 */
bool numr_borrow_float(const numr_t *value, numf_view_t *view);

/**
 * @brief Compute a non-negative real square root, preserving exact integer and rational roots.
 * @param value Borrowed valid real handle, unchanged and never retained.
 * @param precision Valid significant binary precision for an irrational or floating result.
 * @return Independent real owner released with numr_destroy(), or invalid with EINVAL/EDOM/ENOMEM/EOVERFLOW.
 * Negative non-zero inputs require promotion through the complex operation layer. Exact radicands are
 * not rounded before their root; floating signed zero survives. Calls are reentrant.
 */
numr_t numr_sqrt(const numr_t *value, size_t precision);

/**
 * @brief Compute a non-negative real root without first rounding exact source fractions.
 * @param value Borrowed valid non-negative real handle, unchanged and never retained.
 * @param degree Integral root order from two through one hundred.
 * @param precision Valid significant binary precision for a floating result.
 * @return Independent real owner released with numr_destroy(), or invalid with EINVAL/EDOM/ENOMEM/EOVERFLOW.
 * Square roots retain exact integer and rational squares; other orders return a correctly rounded
 * finite value. Floating inputs retain their captured source digits, including a signed zero for odd
 * orders. Negative non-zero inputs require the outer principal complex layer. Calls are reentrant.
 */
numr_t numr_root(const numr_t *value, unsigned long degree, size_t precision);

/**
 * @brief Compute the non-negative real square root of an exact or floating real magnitude.
 * @param value Borrowed valid real-only value, unchanged and never retained.
 * @param precision Valid non-zero significant binary budget for an inexact root.
 * @return Independent real component released with numr_destroy(), or an invalid component with
 * EINVAL/ENOMEM/EOVERFLOW. Exact integer and rational roots retain their exact representation.
 * A floating or named negative source is not negated into a prematurely rounded temporary. No scratch
 * escapes, either signed zero becomes positive zero, and immutable calls are reentrant.
 */
numr_t numr_sqrt_magnitude(const numr_t *value, size_t precision);

/**
 * @brief Combine two real-only values through their concrete representation pair and operation column.
 * @param left Borrowed live real handle, unchanged and never retained.
 * @param right Borrowed live real handle, unchanged and never retained; may equal left.
 * @param operation Valid arithmetic column.
 * @param precision Valid significant binary result precision when either operand is floating.
 * @return Independent owner released with numr_destroy(), or invalid with EINVAL/EDOM/ENOMEM/EOVERFLOW.
 * Integer/rational pairs remain exact. Floating pairs round once; mixed exact/inexact pairs preserve every
 * source bit until the final rounding. Results outlive source temporary scopes; immutable calls are reentrant.
 */
numr_t numr_binary(const numr_t *left, const numr_t *right, numr_operation_t operation, size_t precision);
