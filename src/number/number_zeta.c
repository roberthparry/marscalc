/**
 * @file number_zeta.c
 * @brief Independent native zeta, its slope and height-indexed inverse dispatch.
 *
 * Original sources are captured at guarded precision. Euler--Maclaurin shares cached native
 * logarithms and Bernoulli coefficients; derivative and paired requests evaluate the analytic slope
 * alongside the value, while ordinary value requests omit differentiated work.
 * Native contour counts establish each inverse ordinal; successive guarded refinement supplies
 * result digits without using any reference numerical library. Rounded agreement is experimental.
 * Scalar classified inputs share the mathematical-limit dispatcher before finite scratch or precision caps.
 * A bounded thread-local cache retains successful coarse ordinal certificates for identical probe
 * inputs. Original targets and root digits are still recaptured and recomputed on every invocation.
 */
#include <errno.h>
#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

#include "qfloat-t.h"
#include "number-t.h"
#define MARS_NUMBER_CONTROL_INTERNAL_ACCESS
#include "number_control.h"
#define MARS_NUMBER_INVERSE_INTERNAL_ACCESS
#include "number_inverse.h"
#define MARS_SHARED_NUMBER_ZETA_INVERSE_INTERNAL_ACCESS
#include "number_zeta_inverse.h"
#define MARS_NUMBER_DISPATCH_INTERNAL_ACCESS
#include "number_dispatch.h"
#define MARS_NUMBER_NUMERIC_INTERNAL_ACCESS
#include "number_numeric.h"
#define MARS_NUMBER_SCOPE_INTERNAL_ACCESS
#include "number_scope.h"
#define MARS_NUMBER_ZETA_INTERNAL_ACCESS
#include "number_zeta.h"

static number_t floating(const numf_t *value, size_t bits)
{
    return num_float_publish(value ? numf_with_precision(value, bits) : NULL);
}

static __int128 binary_top(number_t real)
{
    numr_t source = num_real_borrow(real);
    numf_t *owned = NULL;
    const numf_t *value = numr_float_operand(&source, 64, &owned);
    __int128 exponent = value ? numf_top(value) : INT64_MAX;
    numf_free(owned);
    return exponent;
}

static number_t capture(number_t original, size_t bits)
{
    NUM_SCOPE(scope);
    if (!scope) return (number_t){0};
    number_t coordinates[] = {num_real_part(original), num_imag_part(original)}, values[2] = {0};
    for (unsigned i = 0; i < 2; ++i) {
        numr_t source = num_real_borrow(coordinates[i]);
        numf_t *owned = NULL;
        const numf_t *part = numr_float_operand(&source, bits, &owned);
        values[i] = floating(part, bits);
        numf_free(owned);
        if (!num_is_valid(values[i])) return (number_t){0};
    }
    number_t result = num_is_real(original) ? values[0] : num_create_from_parts(values[0], values[1]);
    return number_scope_result(&scope, result);
}

static bool tiny(number_t value, long exponent)
{
    if (!num_is_valid(value)) return false;
    if (num_is_zero(value)) return true;
    return binary_top(value) < exponent;
}

static number_t publish_work_pair(numf_t *parts[2], bool real)
{
    number_t a = num_float_publish(parts[0]);
    parts[0] = NULL;
    if (real) { numf_free(parts[1]); parts[1] = NULL; return a; }
    number_t b = num_float_publish(parts[1]);
    parts[1] = NULL;
    return num_is_valid(a) && num_is_valid(b) ? num_create_from_parts(a, b) : (number_t){0};
}

/* Transfer two independent public owners through one temporary scope without retaining intermediates. */
static bool leave_with_pair(num_scope_t **scope, number_t sum, number_t derivative,
                            number_t *value, number_t *slope)
{
    sum = num_scope_detach(sum);
    derivative = num_scope_detach(derivative);
    num_scope_leave(scope);
    if (!num_scope_register(sum) || !num_scope_register(derivative)) {
        num_destroy(&sum); num_destroy(&derivative);
        return false;
    }
    *value = sum;
    *slope = derivative;
    return true;
}

/* The enclosing numerical scope owns coordinate handles until this captured work is complete. */
static bool capture_work(number_t source, size_t working, number_zeta_work_t *input, numf_t *owned[3])
{
    number_t coordinates[] = {num_real_part(source), num_imag_part(source)};
    if (!num_is_valid(coordinates[0]) || !num_is_valid(coordinates[1])) return false;
    numr_t originals[] = {num_real_borrow(coordinates[0]), num_real_borrow(coordinates[1])};
    bool named = numr_is_named(originals);
    number_t offset = named ? NUM_ZERO : num_sub(coordinates[0], NUM_ONE);
    if (!num_is_valid(offset)) return false;
    size_t inner = working, pole_working = 0;
    if (!named && num_is_real(source) && !num_is_zero(offset)) {
        __int128 exponent = binary_top(offset);
        if (exponent < -32 && exponent != INT64_MIN) {
            /* The regular part stays bounded near1. Its absolute budget can therefore
             * lose the pole's magnitude bits, retaining32 additional work guards. */
            __int128 reduced = (__int128)working + exponent + 32;
            inner = reduced < 64 ? 64 : (size_t)reduced;
            pole_working = working;
        }
    }
    const numf_t *captured[4] = {0};
    bool ok = true;
    for (unsigned part = 0; ok && part < 2; ++part) {
        captured[part] = numr_float_operand(originals + part, inner, owned + part);
        const number_backend_t *backend = num_backend_of(coordinates + part);
        if (captured[part] && !owned[part] && backend->kind == NUMBER_FLOAT && backend->inline_payload) {
            /* The inline Numr envelope is local to this capture; the returned work needs an independent owner. */
            owned[part] = numf_clone(captured[part]);
            captured[part] = owned[part];
        }
        ok = captured[part] != NULL;
    }
    if (ok && numr_kind(originals) == NUMR_FLOAT) {
        /* Ordinary captures borrow every stored source bit, even when inner work is shorter.
         * Subtract at the full work budget: public arithmetic at the input's old precision
         * can discard offset bits away from the cancellation-friendly neighbourhood of1. */
        owned[2] = numf_with_long(captured[0], 1, NUMF_SUBTRACT, working);
        captured[2] = owned[2];
    } else if (ok) {
        numr_t distance = num_real_borrow(offset);
        captured[2] = numr_float_operand(&distance, working, owned + 2);
    }
    captured[3] = captured[1];
    ok = ok && captured[2];
    if (ok) *input = (number_zeta_work_t){.source = {captured[0], captured[1]},
        .offset = {captured[2], captured[3]}, .working = inner, .pole_working = pole_working};
    return ok;
}

/* Inverse callbacks retain independent work and their own temporary numerical scope. */
static bool zeta_work(number_t source, size_t working, number_t *value, number_t *slope)
{
    NUM_SCOPE(scope);
    if (!scope) return false;
    number_zeta_work_t input = {0};
    numf_t *owned[3] = {0}, *values[2] = {0}, *slopes[2] = {0};
    bool ok = capture_work(source, working, &input, owned) &&
              numc_zeta_work_parts(input.source, input.offset, input.working, input.pole_working, values, slopes);
    numf_clear(owned, 3);
    if (!ok) return false;
    bool real = num_backend_of(&source)->kind != NUMBER_COMPLEX;
    number_t sum = publish_work_pair(values, real);
    number_t derivative = publish_work_pair(slopes, real);
    if (!num_is_valid(sum) || !num_is_valid(derivative)) return false;
    return leave_with_pair(&scope, sum, derivative, value, slope);
}

/* The forward scope retains captures while the two expansions share only same-point transient powers. */
static bool zeta_refine_work(number_t source, size_t lower, size_t higher, number_t values[2], number_t slopes[2])
{
    number_zeta_work_t inputs[2] = {0};
    numf_t *owned[2][3] = {{0}}, *raw_values[2][2] = {{0}}, *raw_slopes[2][2] = {{0}};
    bool ok = capture_work(source, lower, inputs, owned[0]) &&
              capture_work(source, higher, inputs + 1, owned[1]) &&
              numc_zeta_work_pair(inputs, raw_values, slopes ? raw_slopes : NULL);
    for (unsigned i = 0; i < 2; ++i) numf_clear(owned[i], 3);
    if (!ok) return false;
    bool real = num_backend_of(&source)->kind != NUMBER_COMPLEX;
    for (unsigned i = 0; i < 2; ++i) {
        values[i] = publish_work_pair(raw_values[i], real);
        if (slopes) slopes[i] = publish_work_pair(raw_slopes[i], real);
        ok = num_is_valid(values[i]) && (!slopes || num_is_valid(slopes[i])) && ok;
    }
    return ok;
}

/* Integral identities settle exact zeros without trying to agree two unrelated tiny EM residuals. */
static number_t value_identity(number_t source, size_t bits, bool *handled)
{
    *handled = false;
    if (!num_is_real(source) || !num_is_integer(source)) return (number_t){0};
    double integer = num_to_double(source);
    number_t result = {0};
    if (integer <= -2 && integer >= -64 && !((long)integer % 2)) {
        *handled = true;
        result = num_new_with_prec_bits(bits);
    } else if (integer > (double)bits + 2) {
        /* zeta(n)-1 < 2^(1-n) lies strictly below half an ulp at one. */
        *handled = true;
        result = num_float_publish(numf_small(1, bits));
    } else if (integer == 0) {
        *handled = true;
        result = num_float_publish(numf_from_fraction(NUM_NEG_ONE, NUM_TWO, bits));
    }
    if (num_is_valid(result) && num_backend_of(&source)->kind == NUMBER_COMPLEX)
        result = num_create_from_parts(result, NUM_ZERO);
    return result;
}

/* Zeta'(0)=-log(2*pi)/2; binary scaling introduces no second significand rounding. */
static number_t zero_slope(number_t source, size_t bits)
{
    number_t constant = num_const_prec(NUM_2PI, bits);
    number_t logarithm = num_is_valid(constant) ? num_log(constant) : (number_t){0};
    number_t result = num_is_valid(logarithm) ? num_neg(num_ldexp(logarithm, -1)) : (number_t){0};
    if (num_is_valid(result) && num_backend_of(&source)->kind == NUMBER_COMPLEX)
        result = num_create_from_parts(result, NUM_ZERO);
    return result;
}

/* Choose useful initial work from original endpoint distances, before capture can erase them.
 * Near a trivial zero, the real displacement is linear and an imaginary displacement enters
 * the real projection quadratically. The pole's regular part is evaluated separately in the
 * worker, so it needs no distance-dependent surplus. The extra endpoint growth allowance avoids
 * repeatedly constructing coarse expansions which cannot resolve those small components.
 * This only selects starting work; the tail majorants and independent wider agreement remain. */
static bool cancellation_guard(number_t source, size_t *initial, size_t *separation)
{
    number_t real = num_real_part(source), imaginary = num_imag_part(source);
    if (!num_is_valid(real) || !num_is_valid(imaginary)) return false;
    double estimate = num_to_double(real);
    if (!isfinite(estimate) || estimate < -64 || estimate > 64) return true;
    __int128 imaginary_exponent = binary_top(imaginary);
    /* Positive real parts keep every finite Dirichlet magnitude below one. A modest
     * height also keeps phase reduction short. Start with the same surplus as the
     * positive integral path; independently rounded work still decides acceptance. */
    if (estimate >= 0 && imaginary_exponent <= 4) { *initial = 48; *separation = 32; }
    else if (estimate >= -2 && imaginary_exponent <= 4) {
        /* On this short left strip, finite-sum growth costs only O(log(N)) bits.
         * Start with16 extra guards; the same remainder and wider-rounding checks
         * still accept or reject the trial, including near a trivial zero below. */
        *initial = 64;
        *separation = 32;
    }
    long centre = (long)(2 * round(estimate / 2));
    bool pole = fabs(estimate - 1) < .25;
    if (pole) centre = 1;
    else if (centre > -2 || fabs(estimate - (double)centre) >= .25) return true;
    bool non_real = !num_is_zero(imaginary);
    if (pole) return true;
    number_t distance = num_sub(real, num_create_from_long(centre));
    if (!num_is_valid(distance)) return false;
    __int128 a = binary_top(distance), exponent = a > imaginary_exponent ? a : imaginary_exponent;
    if (exponent == INT64_MIN || exponent >= -24) return true;
    __int128 required = -exponent * (non_real ? 2 : 1) + 16 * (labs(centre) + 1) + 96;
    if (required > 16384) { errno = ERANGE; return false; }
    if ((size_t)required > *initial) *initial = (size_t)required;
    return true;
}

static number_t forward(number_t source, bool derivative, number_t *paired_slope)
{
    if (paired_slope) *paired_slope = (number_t){0};
    number_t limit = {0};
    int status = num_special_limit(source, derivative ? NUM_LIMIT_ZETA_DERIVATIVE : NUM_LIMIT_ZETA,
                                    0, &limit);
    if (status < 0) return (number_t){0};
    if (status > 0) {
        if (!paired_slope) return limit;
        number_t slope = {0};
        status = num_special_limit(source, NUM_LIMIT_ZETA_DERIVATIVE, 0, &slope);
        if (status != 1) {
            num_destroy(&limit);
            if (!status) errno = EDOM;
            return (number_t){0};
        }
        *paired_slope = slope;
        return limit;
    }
    size_t bits = num_get_effective_prec_bits(source);
    if (!bits || bits > 16384) { errno = ERANGE; return (number_t){0}; }
    NUM_SCOPE(scope);
    if (!scope) return (number_t){0};
    bool handled = false;
    number_t identity = !derivative ? value_identity(source, bits, &handled) : (number_t){0};
    if (handled && !num_is_valid(identity)) return (number_t){0};
    if (num_is_valid(identity) && !paired_slope) return number_scope_result(&scope, identity);
    if (num_is_zero(source)) {
        number_t slope = zero_slope(source, bits);
        if (!num_is_valid(slope)) return (number_t){0};
        if (derivative) return number_scope_result(&scope, slope);
        number_t result = {0};
        if (leave_with_pair(&scope, identity, slope, &result, paired_slope)) return result;
        return (number_t){0};
    }
    /* For positive integral sources through64 the real finite sum is positive and bounded,
     * and the differentiated sum has no large cancellation. The worker's absolute remainder
     * bound2^(24-working) leaves24 guard bits at the first48-bit surplus. Retain independent
     * wider agreement and all larger retries; other sources keep their existing guard policy. */
    bool real_integer = num_is_real(source) && num_is_integer(source);
    double estimate = real_integer ? num_to_double(source) : 0;
    bool positive_integer = real_integer && estimate >= 2 && estimate <= 64;
    size_t initial = positive_integer ? 48 : 96, separation = positive_integer ? 32 : 64;
    if (!positive_integer && !cancellation_guard(source, &initial, &separation)) return (number_t){0};
    if (bits + initial < 64) initial = 64 - bits;
    for (size_t extra = initial; extra <= 16384 && bits + extra + separation <= 32768; extra *= 2) {
        number_t values[2] = {0}, slopes[2] = {0};
        if (!zeta_refine_work(source, bits + extra, bits + extra + separation,
                              values, derivative || paired_slope ? slopes : NULL)) return (number_t){0};
        number_t a = num_is_valid(identity) ? identity : num_const_prec(derivative ? slopes[0] : values[0], bits);
        number_t b = num_is_valid(identity) ? num_clone(identity) : num_const_prec(derivative ? slopes[1] : values[1], bits);
        if (!num_is_valid(a) || !num_is_valid(b)) return (number_t){0};
        if (!num_eq(a, b)) continue;
        /* The only real zeros are the exact negative even identities handled above. */
        if (!derivative && !num_is_valid(identity) && num_is_real(source) && num_is_zero(b)) continue;
        if (!paired_slope) return number_scope_result(&scope, b);
        number_t da = num_const_prec(slopes[0], bits), db = num_const_prec(slopes[1], bits);
        if (!num_is_valid(da) || !num_is_valid(db)) return (number_t){0};
        if (num_eq(da, db)) {
            number_t result = {0};
            if (leave_with_pair(&scope, b, db, &result, paired_slope)) return result;
            return (number_t){0};
        }
    }
    errno = ERANGE;
    return (number_t){0};
}

/* Evaluate the native forward value with independently guarded agreement. */
number_t num_zeta(const number_t source)
{
    return forward(source, false, NULL);
}

/* Reuse the forward expansion's analytic derivative recurrence. */
number_t num_zetap(const number_t source)
{
    return forward(source, true, NULL);
}

/* Share both finite sums, coefficients and refinement passes for independent value and slope owners. */
number_t num_zeta_pair(const number_t source, number_t *derivative)
{
    return derivative ? forward(source, false, derivative) : num_zeta(source);
}

static number_t native_trial(long double real, long double imaginary, size_t bits)
{
    number_t a = num_float_publish(numf_from_qfloat(qf_from_double((double)real), bits));
    number_t b = num_float_publish(numf_from_qfloat(qf_from_double((double)imaginary), bits));
    return num_create_from_parts(a, b);
}

static number_t refine(number_t original, int index, const number_zeta_box_t *box, size_t bits, size_t extra)
{
    NUM_SCOPE(scope);
    if (!scope) return (number_t){0};
    size_t work = bits + extra;
    size_t budget = work < 128 ? work : 128;
    number_t point = native_trial((box->left + box->right) / 2, (box->bottom + box->top) / 2, budget);
    for (unsigned iteration = 0; iteration < 64; ++iteration) {
        if (!number_work_step("Indexed zeta refinement")) return (number_t){0};
        /* Early corrections cannot use thousands of significand bits from the coarse box seed.
         * Recapture the original target as work grows; only full-budget corrections can accept,
         * and final box containment and the independent wider rounding remain unchanged. */
        number_t target = capture(original, budget);
        if (index < 0) target = num_conj(target);
        if (!num_is_valid(target)) return (number_t){0};
        number_t value, slope;
        if (!zeta_work(point, budget, &value, &slope)) return (number_t){0};
        number_t correction = num_div(num_sub(value, target), slope);
        point = num_sub(point, correction);
        if (!num_is_valid(point)) return point;
        if (budget == work && tiny(num_abs(correction), -(long)bits - 40)) {
            double real = num_to_double(num_real_part(point)), imag = num_to_double(num_imag_part(point));
            if (real <= box->left || real >= box->right || imag <= box->bottom || imag >= box->top) break;
            if (index < 0) point = num_conj(point);
            if (num_set_prec_bits(&point, bits)) return (number_t){0};
            return number_scope_result(&scope, point);
        }
        if (budget < work) {
            budget = budget > work / 2 ? work : budget * 2;
            if (num_set_prec_bits(&point, budget)) return (number_t){0};
        }
    }
    errno = ERANGE;
    return (number_t){0};
}

enum { ZETA_BOX_CACHE_SLOTS = 64 };

typedef struct _zeta_box_cache_entry_t {
    long double target[2], radius, right;
    number_zeta_box_t box;
    unsigned index;
    bool real_target, valid;
} zeta_box_cache_entry_t;

static _Thread_local zeta_box_cache_entry_t box_cache[ZETA_BOX_CACHE_SLOTS];

static bool inverse_checkpoint(void *context)
{
    (void)context;
    return number_work_step("Indexed zeta contour");
}

/* Hash numerical words, never long-double padding; exact field comparisons resolve collisions. */
static size_t box_slot(const long double target[2], long double radius, long double right,
                        unsigned index, bool real_target)
{
    double real = (double)target[0], imaginary = (double)target[1];
    uint64_t words[2];
    memcpy(words, &real, sizeof(real)); memcpy(words + 1, &imaginary, sizeof(imaginary));
    int exponent = 0;
    long double fraction = frexpl(radius, &exponent);
    uint64_t mantissa = (uint64_t)ldexpl(fraction, 63);
    uint64_t key = words[0] ^ (words[1] << 17 | words[1] >> 47) ^ mantissa;
    key ^= (uint64_t)(uint32_t)exponent << 32;
    key ^= (uint64_t)(unsigned)right << 1 ^ (uint64_t)index << 16 ^ real_target;
    key ^= key >> 30; key *= UINT64_C(0xbf58476d1ce4e5b9);
    key ^= key >> 27; key *= UINT64_C(0x94d049bb133111eb);
    key ^= key >> 31;
    return (size_t)(key & (ZETA_BOX_CACHE_SLOTS - 1));
}

/* The winding proof includes the complete target-error ball, so its ordinal box is valid for
 * every original source covered by that identical probe request. Precision is deliberately absent
 * from the key: only the coarse certificate is reused. Refinement always receives the original
 * target and final bit budget. The shared helper already caches exact-zero rectangles. */
static bool indexed_box(const long double target[2], long double radius, long double right,
                        bool real_target, unsigned index, number_zeta_box_t *result)
{
    zeta_box_cache_entry_t *entry = NULL;
    bool zero = radius == 0 && target[0] == 0 && target[1] == 0;
    if (!zero && isfinite(target[0]) && isfinite(target[1]) && isfinite(radius) && radius >= 0 &&
        isfinite(right) && right > 1 && right <= 64) {
        entry = box_cache + box_slot(target, radius, right, index, real_target);
        if (entry->valid && entry->target[0] == target[0] && entry->target[1] == target[1] &&
            entry->radius == radius && entry->right == right && entry->index == index &&
            entry->real_target == real_target) {
            *result = entry->box;
            return true;
        }
    }
    if (!number_zeta_indexed_box(target, radius, right, real_target, index, inverse_checkpoint, NULL, result))
        return false;
    if (entry)
        *entry = (zeta_box_cache_entry_t){.target = {target[0], target[1]}, .radius = radius, .right = right,
            .box = *result, .index = index, .real_target = real_target, .valid = true};
    return true;
}

/* Count by height before refining: Newton alone cannot assign a stable ordinal. */
number_t num_zetainvn(const number_t target, const number_t n)
{
    if (!number_work_step("Indexed zeta inverse")) return (number_t){0};
    NUM_SCOPE(scope);
    if (!scope) return (number_t){0};
    double ordinal = num_to_double(n);
    if (!num_is_finite(target) || !num_is_real(n) || !num_is_integer(n) ||
        !isfinite(ordinal) || ordinal == 0 || fabs(ordinal) > 512) { errno = EDOM; return (number_t){0}; }
    int index = (int)ordinal;
    size_t bits = num_get_effective_prec_bits(target);
    if (!bits || bits > 8192) { errno = ERANGE; return (number_t){0}; }
    number_t delta = num_sub(target, NUM_ONE);
    __int128 real_exp = INT64_MIN, imag_exp = INT64_MIN;
    number_t real_delta = num_real_part(delta), imag_delta = num_imag_part(delta);
    if (!num_is_zero(real_delta)) real_exp = binary_top(real_delta);
    if (!num_is_zero(imag_delta)) imag_exp = binary_top(imag_delta);
    __int128 largest = real_exp > imag_exp ? real_exp : imag_exp;
    long double right = num_is_zero(delta) ? 4 : largest >= 2 ? 2 : largest < -60 ? 65 : 4 - (long double)largest;
    number_t coarse_target = capture(target, 128);
    if (!num_is_valid(coarse_target)) return coarse_target;
    long double coarse[] = {num_to_double(num_real_part(coarse_target)), num_to_double(num_imag_part(coarse_target))};
    if (index < 0) coarse[1] = -coarse[1];
    long double error = num_is_zero(target) || num_eq(target, NUM_ONE) ? 0 :
        hypotl(coarse[0], coarse[1]) * 0x1p-48L + 0x1p-100L;
    number_zeta_box_t box;
    if (!indexed_box(coarse, error, right, num_is_real(target),
        (unsigned)abs(index), &box)) return (number_t){0};
    number_t a = refine(target, index, &box, bits, 96);
    if (!num_is_valid(a)) return a;
    number_t b = refine(target, index, &box, bits, 160);
    if (!num_is_valid(b)) return b;
    if (!num_eq(a, b)) { errno = ERANGE; return (number_t){0}; }
    return number_scope_result(&scope, b);
}

/* Preserve the real monotone branch; only mathematical domain selection invokes index +1. */
number_t num_zetainv(const number_t target)
{
    if (!num_is_finite(target)) { errno = EDOM; return (number_t){0}; }
    if (!num_is_real(target))
        return number_inverse_continued(target, NUM_ONE, NUMBER_INVERSE_ZETA, num_get_effective_prec_bits(target));
    if (num_le(target, NUM_ONE)) return num_zetainvn(target, NUM_ONE);
    return num_invzetah_s(target, NUM_ONE);
}
