/**
 * @file number_internal.h
 * @brief Private numeric representations and backend contracts.
 *
 * Defines the number implementation's backend kinds, storage access and shared arithmetic helpers. Other modules
 * should use number_t or src/internal/number_internal.h rather than depend on this complete backend layout.
 *
 * This header is an implementation detail under src/, not an installed public API. Keep its consumers within the
 * documented module boundary and preserve any explicit internal-access guards.
 */

#ifndef MARS_NUMBER_INTERNAL_H
#define MARS_NUMBER_INTERNAL_H

#if !defined(MARS_NUMBER_INTERNAL_ACCESS) && \
    (!defined(__INTELLISENSE__) || !defined(__INCLUDE_LEVEL__) || __INCLUDE_LEVEL__ > 0)
#error "Private header requires MARS_NUMBER_INTERNAL_ACCESS."
#endif

#include <string.h>

#include <mpc.h>

#include "number-t.h"
#define MARS_SHARED_NUMBER_INTERNAL_ACCESS
#include "internal/number_internal.h"

/**
 * @brief Evaluate an integer Lambert W branch using guarded MPC refinement.
 * @param[out] out Initialised caller-owned destination; supplies the requested result precision and may alias z.
 * @param z Borrowed finite argument. Zero is accepted only on branch zero.
 * @param branch Integer branch index, with zero principal and minus one the lower continuation.
 * @param rounding Final MPC rounding mode; intermediate calculations use nearest rounding and guard bits.
 * @return Zero after correction and residual checks pass; minus one for a non-finite input, unsupported zero,
 * exhausted iteration limit or computation cancellation. Failure sets out to NaN. All scratch storage is
 * released before return; calls are independent and honour the thread's active computation budget.
 */
int number_mpc_lambert_w(mpc_ptr out, mpc_srcptr z, int branch, mpc_rnd_t rounding);

/**
 * @brief Evaluate a validated Lambert sum of non-positive polylogarithm order with reusable MPFR/MPC storage.
 * @param a Borrowed finite amplitude.
 * @param q Borrowed finite, non-zero base; an infinite section requires modulus below one.
 * @param z Borrowed finite starting coordinate; powers use the principal branch.
 * @param weight Non-negative polynomial weight, at most 64.
 * @param degree Negated polylogarithm order, from zero through 32.
 * @param count Number of terms, at most 100000, or SIZE_MAX for an infinite section.
 * @param bits Requested result precision, with room for 96 guard bits below 65536.
 * @return Owned real or complex result, or owned NaN for poles, unsupported convergence or cancellation.
 * Release with num_destroy(). Scratch storage is call-local; cancellation follows the active computation.
 */
number_t number_lambert_rational(number_t a, number_t q, number_t z, unsigned weight, unsigned degree,
                                 size_t count, size_t bits);

/**
 * @brief Sum a small-argument real Lambert tail by interchanging its absolutely convergent power series.
 * @param[out] out Initialised, caller-owned MPFR destination, unchanged on failure and disjoint from inputs.
 * @param q Borrowed real base with modulus below 0.9375.
 * @param w Borrowed first polylogarithm argument, with modulus below one and suitably small for acceleration.
 * @param z Borrowed starting coordinate of this tail.
 * @param weight Polynomial weight, zero or one.
 * @param degree Negated polylogarithm order, from zero through four.
 * @param count Tail length, or SIZE_MAX for infinity.
 * @param bits Required absolute accuracy in bits; out also supplies guard precision.
 * @return True after a geometric remainder bound passes; false for unsupported inputs, a work limit or
 * cancellation. All scratch storage is released; no ownership transfers. Independent calls are thread-safe.
 */
bool number_mpfr_lambert_tail(mpfr_ptr out, mpfr_srcptr q, mpfr_srcptr w, mpfr_srcptr z,
                              unsigned weight, unsigned degree, size_t count, size_t bits);

/**
 * @brief Sum a small-argument complex Lambert tail using bounded geometric moments.
 * @param[out] out Initialised, caller-owned MPC destination, unchanged on failure and disjoint from inputs.
 * @param q Borrowed complex base with modulus below 0.9375.
 * @param w Borrowed first polylogarithm argument, with modulus below one and suitably small for acceleration.
 * @param z Borrowed starting coordinate of this tail.
 * @param weight Polynomial weight, zero or one.
 * @param degree Negated polylogarithm order, from zero through four.
 * @param count Tail length, or SIZE_MAX for infinity.
 * @param bits Required absolute accuracy in bits; out also supplies guard precision.
 * @return True after an absolute remainder bound passes; false for unsupported inputs, a work limit or
 * cancellation. Local scratch values are released; no ownership transfers or shared state changes occur.
 */
bool number_mpc_lambert_tail(mpc_ptr out, mpc_srcptr q, mpc_srcptr w, mpc_srcptr z,
                             unsigned weight, unsigned degree, size_t count, size_t bits);

/**
 * @brief Calculate a positive integer series denominator exactly when it fits a machine word.
 * @param base Positive integer base; series callers supply at least one.
 * @param exponent Non-negative integer exponent; zero returns one.
 * @return Exact base raised to exponent, or zero when a product would overflow unsigned long.
 * @note Thread-safe, allocation-free and logarithmic in exponent. No ownership transfers. A zero return
 * selects the caller's arbitrary-precision denominator calculation; it must never be used as a divisor.
 */
unsigned long number_series_integer_power(unsigned long base, unsigned long exponent);

/**
 * @brief Prepare a known long prefix of even zeta and normalised Bernoulli coefficients.
 * @param count Number of coefficients, from 32 through 1024; zeta orders range from two through 2*count.
 * @param precision Requested relative bits, from 1024 through 16224.
 * @return True when the bounded cache contains the requested prefix; false for unsupported sizes, insufficient
 * cache space, non-finite conversion or a nearby cached prefix needing at most sixteen additional entries.
 * Ordinary requests remain available after either result. This operation uses an exact tangent-number recurrence and guarded
 * conversion. Local integers are released before return; no ownership transfers. Shared coefficient access is
 * serialised. Cache contents and precision upgrades remain valid after an incomplete reservation attempt.
 */
bool number_coefficient_zeta_prefix(size_t count, mpfr_prec_t precision);

/**
 * @brief Optionally prepare a long ordinary Bernoulli prefix from exact positive tangent numbers.
 * @param[in] count Number of even Bernoulli coefficients, from 32 to 1024.
 * @param[in] precision Requested coefficient precision in bits, from 1024 to 16224.
 * @return True when the complete prefix is ready. False for unsupported requests, a bounded-cache limit,
 * short growth better handled by ordinary extension, lock failure or non-finite conversion. Valid earlier
 * entries remain usable, and higher-precision entries are preserved. No pointers or ownership are transferred.
 * The shared cache is mutex-protected; this operation is thread-safe and retains at most the module cache limit.
 */
bool number_coefficient_bernoulli_prepare(size_t count, mpfr_prec_t precision);

/**
 * @brief Attempt an integer polylogarithm using finite power blocks and directed error bounds.
 * @param[out] out Initialised caller-owned MPC destination, selecting 384 through 16384 result bits.
 * May alias input; unchanged on failure.
 * @param order Integer order from two through 32.
 * @param[in] input Borrowed finite argument with non-zero modulus at most 0.9.
 * @return True only when absolute roundoff and geometric-tail bounds meet the requested precision;
 * false selects the ordinary evaluator for unsupported parameters or an exhausted iteration/error budget.
 * An explicitly aliased input is updated only on success; no shared state is modified. All local power storage
 * is cleared before return, and no pointers escape. Independent calls are thread-safe; clear out using mpc_clear().
 */
bool number_mpc_polylog_blocks(mpc_ptr out, unsigned order, mpc_srcptr input);

/**
 * @brief Evaluate the principal complex dilogarithm with native analytic continuation.
 * @param[out] out Initialised caller-owned MPC destination selecting precision; may alias z.
 * @param[in] z Borrowed complex argument, valid for the duration of this synchronous call.
 * @param rnd Final MPC rounding direction used by the evaluator.
 * @return Zero after writing the value, including NaN for non-finite unsupported inputs. Local temporaries
 * are released before return; no ownership transfers. Independent calls use disjoint scratch storage and
 * synchronised mathematical coefficient access. Clear out using mpc_clear() when finished.
 */
int number_mpc_dilog(mpc_ptr out, mpc_srcptr z, mpc_rnd_t rnd);

/**
 * @brief Attempt the lower-gamma series sum z^n/(a+1)_n using guarded binary splitting.
 * Also supplies the Kummer representation of complex error functions when a=1/2 and z is their squared argument.
 * @param[out] out Initialised MPC destination, selecting 640 through 32768 working bits; may alias an input.
 * Unchanged when the attempt fails.
 * @param[out] absolute_sum Initialised MPFR destination for a directed majorant of the absolute series.
 * Must be disjoint from all complex inputs and out; unchanged on failure.
 * @param[in] a Borrowed finite order with real part in [0.125,16] and imaginary part in [-1,1].
 * @param[in] z Borrowed finite non-zero argument with modulus at most eight.
 * @param target Required result bits, at least 32 below out's working precision.
 * @return True only after geometric-tail and roundoff bounds pass; false selects the ordinary series outside
 * these limits or on an exhausted error budget. No shared state is modified. All local recursive scratch is
 * released before return. Independent calls are thread-safe; callers clear their own output destinations.
 */
bool number_mpc_gamma_series(mpc_ptr out, mpfr_ptr absolute_sum, mpc_srcptr a, mpc_srcptr z, mpfr_prec_t target);

/**
 * @brief Attempt the high-precision Lerch defining sum with finite weighted binomial blocks.
 * @param[out] out Caller-owned initialised MPC destination, unchanged if the attempt fails.
 * @param[in] argument Borrowed complex z, with modulus strictly below one.
 * @param[in] order Borrowed finite complex exponent s.
 * @param[in] offset Borrowed finite complex offset a, away from defining-series poles.
 * @param bits Required result precision in bits; supported attempts use 512 through 8192 bits.
 * @return True only when explicit series-tail and absolute roundoff bounds meet the requested accuracy;
 * false selects the ordinary defining series for unsupported parameters, allocation failure or exhausted bounds.
 * No input is modified. Bounded local moments are released within the call; no ownership transfers or new
 * persistent moment storage is introduced. A mutex protects one checked result (at most 16 KiB of significands),
 * keyed by exact arguments, signed branch-cut zeros and verified precision. Independent calls receive copies.
 */
bool number_lerch_blocks(mpc_ptr out, mpc_srcptr argument, mpc_srcptr order, mpc_srcptr offset, mpfr_prec_t bits);

/**
 * @brief Attempt a real Lerch defining sum using guarded MPFR arithmetic.
 * @param[out] out Initialised caller-owned MPFR destination, unchanged on failure.
 * @param[in] argument Borrowed finite real z represented as MPC, with |z| < 1.
 * @param[in] order Borrowed finite real s represented as MPC.
 * @param[in] offset Borrowed positive real a represented as MPC.
 * @param target Required result precision in bits, at most 65408.
 * @return True only after explicit geometric-tail and roundoff bounds pass; false for unsupported inputs
 * or exhausted bounds. Inputs must not alias out. All temporary storage is released within the call and shared
 * exact-key cache copies are thread-safe; the caller retains out and clears it with mpfr_clear().
 */
bool number_lerch_real(mpfr_ptr out, mpc_srcptr argument, mpc_srcptr order, mpc_srcptr offset, mpfr_prec_t target);

/**
 * @brief Attempt a finite rational Lerch evaluation at order minus degree.
 * @param[out] out Caller-owned initialised MPC destination, unchanged on rejection or exhausted error bounds.
 * @param[in] argument Borrowed finite number representing z, with modulus at most fifteen sixteenths.
 * @param[in] offset Borrowed finite number representing a, with modulus at most sixteen.
 * @param degree Non-negative integer m, supported from zero through sixty-four.
 * @param target Required result precision in bits; guarded working precision must not exceed 65536 bits.
 * @return True after checking the polynomial's absolute arithmetic error against the final relative target;
 * false selects the ordinary series. Inputs are converted again at the guarded precision so exact rational
 * operands retain their accuracy. No ownership transfers; the caller clears out with mpc_clear(). All scratch
 * storage is local and released before return, with no retained state or additional synchronisation requirement.
 */
bool number_lerch_integer(mpc_ptr out, const number_t argument, const number_t offset,
                          unsigned degree, mpfr_prec_t target);

/**
 * @brief Copy zeta(n) from the bounded numeric coefficient cache at the output's precision.
 * @param[out] out Caller-owned initialised MPFR destination; its precision is preserved.
 * @param[in] order Integer n, at least two.
 * @return Zero on success; minus one on an invalid order or cache-lock failure. Invalid values become NaN.
 * @note Thread-safe copies retain no borrowed cache pointers. Bounds affect retention only; larger requests
 * are evaluated without caching. The destination remains caller-owned and is cleared with mpfr_clear().
 */
int number_coefficient_zeta(mpfr_ptr out, unsigned long order);

/**
 * @brief Copy the even Bernoulli coefficient B_(2k) at the output's working precision.
 * @param[out] out Caller-owned initialised MPFR destination; its precision is preserved.
 * @param[in] index Positive k, no larger than ULONG_MAX/2.
 * @return Zero on success; minus one on invalid input or cache-lock failure, with invalid values set to NaN.
 * @note Copies are protected by the shared cache mutex. No cache ownership is transferred; clear out normally.
 * Requests exceeding the bounded cache are calculated without retention.
 */
int number_coefficient_bernoulli(mpfr_ptr out, size_t index);

/**
 * @brief Copy the factorial-normalised coefficient B_(2k)/(2k)! for Euler–Maclaurin summation.
 * @param[out] out Caller-owned initialised MPFR destination, retained at its existing precision.
 * @param[in] index Positive k, no larger than ULONG_MAX/2.
 * @return Zero on success; minus one on invalid input or cache-lock failure. Invalid values become NaN.
 * @note Uses the same thread-safe bounded retention policy as the ordinary coefficients. The caller clears
 * out with mpfr_clear(); no cache entry or borrowed pointer escapes the call. Guarded even-prefix recurrence
 * shares inverse-factorial coefficients within that memory budget; larger requests retain direct evaluation.
 */
int number_coefficient_normalised(mpfr_ptr out, size_t index);

/**
 * @brief Copy a positive integer's natural logarithm at the destination precision.
 * @param[out] out Caller-owned initialised MPFR destination, whose precision is preserved.
 * @param[in] value Positive integer; zero is invalid and produces NaN.
 * @return Zero on success; minus one on invalid input or a cache-lock failure, with NaN in out.
 * Integer logarithms share the bounded thread-safe coefficient cache. Higher-precision entries supply rounded
 * copies for lower requests; oversized inputs or precisions are calculated without retention. The caller retains
 * out and clears it with mpfr_clear(); no cache storage or ownership escapes the call.
 */
int number_integer_logarithm(mpfr_ptr out, unsigned long value);

/**
 * @brief Evaluate the finite sum of n^(-s), for integers 1 <= n < endpoint, at sum's precision.
 * @param[out] sum Caller-owned initialised MPC destination, replaced with the sum.
 * @param[out] derivative Optional caller-owned initialised MPC destination, replaced with the derivative in s.
 * @param[in] argument Borrowed complex exponent s, valid for this call; must not alias either output.
 * @param[in] endpoint Exclusive positive upper bound of the finite sum.
 * @return Nothing; both outputs receive the result or the propagated non-finite arithmetic value.
 * @note The outputs must be distinct and have matching precision. Temporary factorised powers are bounded;
 * larger requests and allocation failures use direct summation. All temporary ownership stays in the call.
 * The shared sieve is initialised once, making independent calls thread-safe. This helper has no persistent state
 * depending on s and does not set an evaluation error; non-finite arithmetic propagates through the outputs.
 */
void number_zeta_finite_sum(mpc_ptr sum, mpc_ptr derivative, mpc_srcptr argument, unsigned long endpoint);

/**
 * @brief Sum real integer Dirichlet terms and their optional order derivatives using MPFR.
 * @param[out] sum Initialised caller-owned MPFR destination.
 * @param[out] derivative Optional distinct MPFR destination at the same precision.
 * @param[in] argument Borrowed exponent, distinct from both outputs.
 * @param endpoint Exclusive positive integer endpoint.
 * @return Nothing; non-finite arithmetic propagates. Temporary powers are bounded to eight MiB and released
 * within the call. Allocation failure selects direct summation. Independent calls are thread-safe.
 */
void number_zeta_finite_sum_real(mpfr_ptr sum, mpfr_ptr derivative, mpfr_srcptr argument, unsigned long endpoint);

/**
 * @brief Attempt a finite shifted Dirichlet sum through bounded binomial blocks.
 * @param[out] sum Caller-owned initialised MPC destination selecting the finite sum's precision.
 * @param[out] derivative Optional distinct MPC destination at the same precision, receiving its order derivative.
 * @param[in] argument Borrowed finite complex exponent, of modulus at most sixteen.
 * @param[in] offset Borrowed shift with real part at least one quarter and modulus at most sixteen.
 * @param count Number of consecutive terms starting at offset, between 64 and 4096.
 * @return True after the finite expansion's absolute truncation and roundoff bounds pass; false selects the
 * caller's ordinary summation. Failed destinations are unchanged. Supported output precisions are 1024–8320 bits.
 * Inputs must not alias outputs. Temporary coefficients remain local; a mutex protects one bounded checked
 * finite sum keyed by exact arguments, signed zeros, term count and verified precision. No ownership transfers.
 */
bool number_zeta_shifted_sum(mpc_ptr sum, mpc_ptr derivative, mpc_srcptr argument, mpc_srcptr offset,
                             unsigned long count);

/**
 * @brief Evaluate real Riemann or Hurwitz zeta, optionally sharing its analytic order derivative.
 * @param[out] out Initialised caller-owned MPFR destination selecting the target precision.
 * @param[out] derivative Optional distinct MPFR destination at matching precision.
 * @param[in] argument Borrowed finite exponent; may alias out because rounding occurs after evaluation.
 * @param[in] offset Borrowed positive finite Hurwitz offset, or NULL for Riemann zeta.
 * @param budget Maximum Bernoulli corrections, at least four.
 * @param guard Additional absolute stopping-check bits.
 * @return Zero on convergence, minus one for unsupported inputs or exhausted bounds. Failed outputs must
 * be discarded. All outputs remain caller-owned; clear with mpfr_clear(). Shared cache copies are thread-safe.
 */
int number_zeta_real(mpfr_ptr out, mpfr_ptr derivative, mpfr_srcptr argument, mpfr_srcptr offset,
                     size_t budget, unsigned guard);

/**
 * @brief Evaluate complex Riemann zeta and optionally its analytic derivative together.
 * @param[out] out Initialised MPC destination selecting the required precision; must not alias s.
 * @param[out] slope Optional distinct MPC destination at the same precision, or NULL.
 * @param s Borrowed finite exponent away from the pole, unchanged and not retained.
 * @param rnd Rounding mode used for the final copies.
 * @return Zero on convergence, minus one on exhausted tail bounds. Failed outputs must be discarded.
 * Destinations remain caller-owned and require mpc_clear(); bounded shared coefficient caches are thread-safe.
 */
int number_mpc_zeta_pair(mpc_ptr out, mpc_ptr slope, mpc_srcptr s, mpc_rnd_t rnd);

/**
 * @brief Refine a height-ordered, non-real inverse of Riemann zeta.
 * @param target Borrowed finite target; its effective precision selects the result precision.
 * @param index Non-zero ordinal: positive above the real axis, negative below it.
 * @return Owned complex result, released with num_destroy(), or NaN on unresolved ordering,
 * convergence, resource or cooperative cancellation failure. Inputs and global precision remain unchanged.
 */
number_t number_zetainvn_value(number_t target, int index);

/**
 * @brief Add the Euler–Maclaurin integral, endpoint and Bernoulli tail to a finite zeta sum.
 * @param[in,out] sum Caller-owned initialised MPC accumulator containing the finite value sum.
 * @param[in,out] derivative Optional matching MPC accumulator containing the finite derivative in s.
 * @param[in] argument Borrowed exponent s; must not alias an accumulator.
 * @param[in] endpoint Borrowed first omitted base, on the principal logarithm branch; must not alias an accumulator.
 * @param[in] target Required result precision in bits; accumulators must have at least 128 extra working bits.
 * @param[in] budget Maximum number of Bernoulli corrections, at least four.
 * @param[in] guard Additional bits required by the absolute correction stopping check.
 * @return Zero after convergence, or minus one on exhausted corrections, non-finite arithmetic or coefficient failure.
 * Failed accumulators are unspecified and must not be accepted as results. The pole at s=1 receives signed infinity.
 * Both accumulators remain caller-owned and distinct, with identical precision; clear them with mpc_clear().
 * All per-call state is local; shared coefficient copies use the bounded thread-safe cache.
 */
int number_zeta_tail(mpc_ptr sum, mpc_ptr derivative, mpc_srcptr argument, mpc_srcptr endpoint,
                     mpfr_prec_t target, size_t budget, unsigned guard);

/**
 * @brief Attempt a zeta tail with checked, adaptively shortened rising-product state.
 * @param[in,out] sum Caller-owned initialised MPC finite-sum accumulator, unchanged on failure.
 * @param[in,out] derivative Optional distinct matching MPC derivative accumulator, unchanged on failure.
 * @param[in] argument Borrowed exponent; must not alias either accumulator.
 * @param[in] endpoint Borrowed first omitted base; must not alias either accumulator.
 * @param target Requested precision, supported from 1024 through 8192 bits.
 * @param budget Maximum Bernoulli corrections, supported up to 8192.
 * @param guard Additional absolute correction stopping-check bits.
 * @return True only after convergence and a successful propagated absolute-error check. False leaves both
 * outputs unchanged and requests the ordinary full-state tail. Accumulators require 128 through 512 guard bits
 * and remain caller-owned; release with mpc_clear(). All scratch storage is local; coefficient copies are thread-safe.
 */
bool number_zeta_tail_short(mpc_ptr sum, mpc_ptr derivative, mpc_srcptr argument, mpc_srcptr endpoint,
                            mpfr_prec_t target, size_t budget, unsigned guard);

/**
 * @brief Copy log(offset + index), reusing bounded logarithms for the most recently used exact offset.
 * @param[out] out Caller-owned initialised MPC destination, whose precision is preserved.
 * @param[in] offset Borrowed complex offset; must not alias out and remains valid throughout this call.
 * @param[in] index Non-negative integer shift.
 * @return Nothing; out receives the logarithm or the corresponding MPC non-finite value.
 * @note Thread-safe calls copy values; no cache pointer or ownership escapes. Offset changes release old entries.
 * Requests beyond retention limits, locking failures and non-finite logarithms use direct evaluation. Arithmetic
 * domain errors propagate as MPC non-finite values. The caller clears out normally with mpc_clear().
 */
void number_zeta_logarithm(mpc_ptr out, mpc_srcptr offset, unsigned long index);

/**
 * @brief Copy (offset+index)^(-exponent), retaining bounded exact-key Dirichlet powers between evaluations.
 * @param[out] out Initialised caller-owned MPC destination selecting precision; must not alias either key.
 * @param[in] offset Borrowed finite complex offset selecting the principal logarithm branch.
 * @param[in] exponent Borrowed finite complex exponent.
 * @param index Non-negative integer shift, used as a direct cache index when eligible.
 * @return Nothing; out receives the value or propagated non-finite arithmetic. Cache failures use direct evaluation.
 * Non-integral powers use guarded logarithm/exponential composition, sharing offset logarithms when orders change.
 * Integral orders and exceptional magnitudes retain direct MPC power evaluation and its signed-zero conventions.
 * The eight-MiB cache copies values under a mutex, retains at most one exact key pair and never exposes ownership.
 * Both keys remain valid throughout this call; the caller clears out normally. Independent calls are thread-safe.
 */
void number_dirichlet_power(mpc_ptr out, mpc_srcptr offset, mpc_srcptr exponent, unsigned long index);

/**
 * @brief Bound a complex modulus from above using |real| + |imag| and upward rounding.
 * @param[out] out Caller-owned initialised MPFR destination, distinct from both components of value.
 * @param[in] value Borrowed complex input, valid during this call.
 * @return Nothing; out receives the upper bound, with non-finite components propagated.
 * @note No allocation or ownership transfer occurs. NaNs and infinities propagate. Independent calls are
 * thread-safe. This conservative bound is for convergence checks, not a replacement for the mathematical modulus.
 */
void number_mpc_abs_upper(mpfr_ptr out, mpc_srcptr value);

/**
 * @brief Bound a complex modulus from below using max(|real|, |imag|) and downward rounding.
 * @param[out] out Caller-owned initialised MPFR destination, distinct from both components of value.
 * @param[in] value Borrowed complex input, valid during this call.
 * @return Nothing; out receives the lower bound, with non-finite components propagated.
 * @note No allocation or ownership transfer occurs. NaNs and infinities propagate. Independent calls are
 * thread-safe; clear out using mpfr_clear() when finished. Use this only where a conservative bound is sufficient.
 */
void number_mpc_abs_lower(mpfr_ptr out, mpc_srcptr value);

/**
 * @brief Try a checked product-tree sum of w^k/((a)_k*(b)_k), optionally weighted by power+2*k.
 * @param[out] out Initialised caller-owned MPC destination selecting working precision; may alias an input.
 * @param[in] a Borrowed first rising-factorial parameter, valid throughout the call.
 * @param[in] b Borrowed second rising-factorial parameter, valid throughout the call.
 * @param[in] w Borrowed series argument, valid throughout the call.
 * @param[in] power Optional borrowed derivative weight; NULL selects the unweighted sum.
 * @param target Required result precision in bits, with guard bits supplied by out's working precision.
 * @return True after proving the tail and roundoff bounds; false leaves out unchanged for a caller-owned fallback.
 * Supports bounded positive-real-part parameters and working precision 1024..16384 bits, with a higher crossover
 * for wholly real inputs. All scratch storage is released internally; independent calls are thread-safe.
 */
bool number_mpc_two_lower_series(mpc_ptr out, mpc_srcptr a, mpc_srcptr b, mpc_srcptr w,
                                  mpc_srcptr power, mpfr_prec_t target);

/**
 * @brief Multiply finite complex values using at most three real products within an absolute error budget.
 * @param[out] out Caller-owned initialised MPC destination; may alias either input.
 * @param[in] left Borrowed finite complex multiplicand.
 * @param[in] right Borrowed finite complex multiplier.
 * @param[in,out] scratch Four distinct initialised MPFR temporaries at out's precision, disjoint from all operands.
 * @return Nothing. Each component's absolute error is at most 16*2^(-p)*|left|_1*|right|_1 for precision p,
 * away from exponent underflow/overflow. Two real operands need one real product; exactly one needs two.
 * This is guarded series arithmetic, not correctly rounded MPC
 * multiplication, and does not promise signed-zero conventions. Only use inside an explicit absolute
 * roundoff allowance. No allocation or ownership transfer occurs; independent scratch storage is thread-safe.
 */
void number_mpc_mul_guarded(mpc_ptr out, mpc_srcptr left, mpc_srcptr right, mpfr_t *scratch);

/**
 * @brief Select a coefficient precision from an absolute bound on a polygamma asymptotic term.
 * @param[in,out] factorial Caller-owned MPFR state, with at least 64 bits; for supported budgets, index one
 * initialises it and successive contiguous indices advance (2*index+order-1)! using upward rounding.
 * @param[out] bound Caller-owned MPFR scratch, with at least 64 bits and distinct from the other operands.
 * @param[in] power_upper Borrowed finite positive upper bound on the current full-precision power's modulus.
 * @param[in] index One-based Bernoulli index, supplied in increasing contiguous order during an evaluation.
 * @param[in] order Polygamma order; zero denotes the digamma coefficient B_(2n)/(2n).
 * @param[in] work Original working precision in bits, retained for unsupported or non-finite budgets.
 * @return A precision between 128 and work for work in 640..65536 and orders up to 64; otherwise work.
 * Shortened coefficients retain an absolute weighted error below 2^(-work-32), including rounded integer
 * coefficient factors. Powers, terms and accumulators must retain work precision. No state or ownership is
 * retained. Independent caller-owned state is thread-safe; clear the state and scratch with mpfr_clear().
 */
mpfr_prec_t number_polygamma_coefficient_precision(mpfr_ptr factorial, mpfr_ptr bound, mpfr_srcptr power_upper,
                                                   size_t index, unsigned order, mpfr_prec_t work);

/**
 * @brief Optionally prepare the Bernoulli prefix required by a guarded polygamma asymptotic expansion.
 * @param[in] inverse_upper Borrowed finite positive upper bound on the modulus of the inverse shifted argument.
 * @param[in] order Polygamma order, with zero denoting digamma.
 * @param[in] target Required output precision in bits.
 * @param[in] work Guarded coefficient working precision in bits.
 * @return Nothing. Unsupported budgets or cache-preparation failures leave ordinary coefficient lookup in use.
 * Uses a directed 64-bit factorial/power majorant, work in 1024..8320 and orders through 64. No operand is
 * modified and no ownership is transferred. The optional shared coefficient preparation is thread-safe.
 */
void number_polygamma_prepare(mpfr_srcptr inverse_upper, unsigned order, mpfr_prec_t target, mpfr_prec_t work);

/**
 * @brief Sum a finite right-half-plane reciprocal-power recurrence using polynomial blocks.
 * @param[out] out Caller-owned MPC destination, disjoint from base, at the guarded working precision.
 * @param[in,out] base Positive-real-part initial argument; advanced by the number of summed unit shifts.
 * @param[in] power Reciprocal power, from one to four.
 * @param[in] limit Required final argument modulus, from one to 65536; blocks may overshoot by fifteen shifts.
 * @return True on success, with out = sum((original_base+k)^(-power)). False for unsupported precision,
 * power, limit or argument, leaving both operands unchanged. Requires equal precisions in 640..32768 and
 * 128 caller-supplied guard bits for the polynomial and Newton-identity cancellation. No retained state or
 * ownership transfer occurs. Independent calls are thread-safe; release operands normally with mpc_clear().
 */
bool number_mpc_reciprocal_sum(mpc_ptr out, mpc_ptr base, unsigned power, unsigned long limit);

/**
 * @brief Sum a finite positive-real reciprocal-power recurrence using the guarded polynomial kernel.
 * @param[out] out Caller-owned MPFR destination, disjoint from base, at the guarded working precision.
 * @param[in,out] base Positive initial argument, advanced by the summed unit shifts.
 * @param[in] power Reciprocal power from one to four.
 * @param[in] limit Required final argument, from one to 65536; blocks may overshoot by fifteen shifts.
 * @return True on success; false leaves both operands unchanged for unsupported arguments or unequal
 * precisions outside 640..32768. The caller must supply 128 guard bits. No retained state or ownership
 * transfer occurs. Independent calls are thread-safe; release operands normally with mpfr_clear().
 */
bool number_mpfr_reciprocal_sum(mpfr_ptr out, mpfr_ptr base, unsigned power, unsigned long limit);

/**
 * @brief Conservatively test a scaled series term against a relative precision target using binary exponents.
 * @param[in] term_upper Caller-owned finite non-negative upper bound on the omitted term or tail.
 * @param[in] sum_lower Caller-owned finite non-negative lower bound on the absolute result scale.
 * @param[in] bits Positive required relative precision in bits.
 * @param[in] factor_bits Non-negative exponent bounding an additional multiplier by at most 2^factor_bits.
 * @return True only when the scaled upper bound is proved smaller than sum_lower times 2^(-bits).
 * A zero upper bound is accepted even with a zero scale. Invalid bounds, non-positive precision, exponent
 * overflow or an inconclusive comparison return false. No allocation, mutation or ownership transfer occurs;
 * both inputs remain valid throughout the call and independent calls are thread-safe.
 */
bool number_series_small(mpfr_srcptr term_upper, mpfr_srcptr sum_lower, mpfr_prec_t bits, unsigned factor_bits);

/**
 * @brief Refine the established real inverse-gamma branch with increasing working precision.
 * @param[in,out] value Caller-owned initialised MPFR input, replaced with its inverse-gamma value at the same precision.
 * @return Zero on success or a rejected real-domain input, minus one if checked refinement cannot converge.
 * @note Rejected inputs and refinement failures become NaN. The fixed-precision seed chooses the existing real
 * branch but never limits final accuracy. No ownership transfers; clear value with mpfr_clear(). Independent
 * calls use local temporaries and are thread-safe subject to the ordinary fixed-precision seed's contract.
 */
int number_mpfr_gammainv_mut(mpfr_t value);

/**
 * @brief Evaluate complex gamma with guarded recurrence and a bounded Stirling remainder.
 * @param[out] out Initialised caller-owned destination, selecting precision; may alias input.
 * @param[in] input Borrowed finite complex argument outside gamma's poles.
 * @param rounding Final rounding mode.
 * @return Zero on success, minus one with NaN on invalid input or exhausted working limits.
 * No ownership transfers. Local temporaries are released; coefficient-cache access is synchronised.
 */
int number_mpc_gamma(mpc_ptr out, mpc_srcptr input, mpc_rnd_t rounding);

/**
 * @brief Evaluate the analytic logarithm of gamma on the plane cut along the non-positive real axis.
 * @param[out] out Initialised caller-owned destination, selecting precision; may alias input.
 * @param[in] input Borrowed finite argument, retained throughout the call.
 * @param rounding Final rounding mode.
 * @return Zero on success, minus one with NaN at poles or when bounded refinement cannot finish.
 * Local temporaries are released and shared coefficient access is synchronised; no pointers escape.
 */
int number_mpc_lgamma(mpc_ptr out, mpc_srcptr input, mpc_rnd_t rounding);

/**
 * @brief Evaluate complex digamma using recurrence, reflection and cached asymptotic coefficients.
 * @param[out] out Initialised caller-owned destination selecting precision; may alias z.
 * @param[in] z Borrowed argument outside the digamma poles.
 * @param rnd Final rounding mode.
 * @return Zero on success or minus one if convergence or cache access fails.
 * No ownership transfers; local temporaries and synchronised coefficients permit independent calls.
 */
int number_mpc_digamma_mut(mpc_ptr out, mpc_srcptr z, mpc_rnd_t rnd);

/**
 * @brief Refine the complex inverse-gamma branch selected by its logarithmic starting estimate.
 * @param[out] out Initialised caller-owned destination selecting precision; may alias input.
 * @param[in] input Borrowed finite, non-zero complex gamma value.
 * @param rounding Final rounding mode.
 * @return Zero after a checked logarithmic residual, minus one with NaN on unresolved refinement.
 * Seeds determine the branch only. No storage escapes and independent calls are thread-safe.
 */
int number_mpc_gammainv(mpc_ptr out, mpc_srcptr input, mpc_rnd_t rounding);

/** @brief Requested incomplete-gamma quantity; the dispatcher supplies the same mode to all complex inputs. */
typedef enum {
    NUMBER_GAMMA_LOWER, /**< Unregularised lower gamma. */
    NUMBER_GAMMA_UPPER, /**< Unregularised upper gamma. */
    NUMBER_GAMMA_P,     /**< Lower gamma divided by complete gamma. */
    NUMBER_GAMMA_Q      /**< Upper gamma divided by complete gamma. */
} number_gamma_mode_t;

/**
 * @brief Evaluate the principal incomplete-gamma series without fixed-precision conversion.
 * @param[out] out Initialised caller-owned destination, selecting precision; may alias either input.
 * @param[in] order Borrowed gamma order, excluding lower-gamma poles at non-positive integers.
 * @param[in] argument Borrowed finite argument for the principal power, non-zero unless Re(order)>0.
 * @param mode Requested lower, upper or regularised value.
 * @param rounding Final rounding mode.
 * @return Zero on a tail- and cancellation-checked value; minus one with NaN outside supported working limits.
 * Local storage is released. Shared Bernoulli coefficients are accessed under their cache lock.
 */
int number_mpc_gammainc(mpc_ptr out, mpc_srcptr order, mpc_srcptr argument,
                        number_gamma_mode_t mode, mpc_rnd_t rounding);

/**
 * @brief Sum the real non-negative integer-order Legendre chi series on |z| < 0.95.
 * @param[out] out Caller-owned initialised MPFR destination, preserved at its existing precision.
 * @param[in] order Non-negative integer order.
 * @param[in] input Borrowed real argument; may alias out and must remain valid for this call.
 * @return Zero for a verified sum, one outside the direct-series region without modifying out, or minus one
 * for insufficient convergence or roundoff accuracy, setting out to NaN.
 * @note All scratch storage is local. No ownership transfers; the caller clears out normally. Independent
 * calls are thread-safe. The dispatcher retains analytic continuation through the established polylogarithms.
 */
int number_mpfr_chi_series(mpfr_ptr out, unsigned long order, mpfr_srcptr input);

/**
 * @brief Sum the complex non-negative integer-order Legendre chi series on |z| < 0.95.
 * @param[out] out Caller-owned initialised MPC destination, preserved at its existing precision.
 * @param[in] order Non-negative integer order.
 * @param[in] input Borrowed complex argument; may alias out and remains valid during this call.
 * @return Zero for a verified sum, one outside the direct-series region without modifying out, or minus one
 * on insufficient convergence or roundoff accuracy, with out set to NaN.
 * @note Local scratch values own their allocations. No pointers or ownership escape; clear out with mpc_clear().
 * Independent calls are thread-safe. The caller supplies the existing continuation outside this region.
 */
int number_mpc_chi_series(mpc_ptr out, unsigned long order, mpc_srcptr input);

/* Scoped allocation services implemented by number_core.c. */
void *number_scope_mem_alloc(size_t size, size_t align);
void *number_scope_mem_calloc(size_t count, size_t size, size_t align);
void *number_scope_mem_alloc_heap(size_t size, size_t align);
void *number_scope_mem_calloc_heap(size_t count, size_t size, size_t align);
void *number_scope_mem_realloc(void *ptr, size_t size, size_t align);
void number_scope_mem_free(void *ptr);
bool number_scope_mem_is_arena_ptr(const void *ptr);

typedef enum _number_kind_t {
    NUMBER_INVALID,
    NUMBER_DOUBLE,
    NUMBER_QFLOAT,
    NUMBER_QCOMPLEX,
    NUMBER_MPZ,
    NUMBER_MPQ,
    NUMBER_MPFR,
    NUMBER_CDOUBLE,
    NUMBER_COMPLEX
} number_kind_t;

typedef enum _number_math_family_t {
    NUMBER_MATH_INVALID,
    NUMBER_MATH_QREAL,
    NUMBER_MATH_QCOMPLEX,
    NUMBER_MATH_MPFR,
    NUMBER_MATH_COMPLEX
} number_math_family_t;

/*
 * Representation vtable: payload lifetime, conversion, predicates and the
 * primitive same-backend operations needed throughout the number module.
 * Higher mathematical functions are dispatched by number_maths.c according
 * to math_family; they are deliberately not repeated in every backend vtable.
 */
typedef struct _number_vtable_t {
    number_kind_t kind;
    number_math_family_t math_family;
    bool exact;
    bool is_complex;
    void (*destroy_payload)(number_t *number);
    void *(*scope_payload)(const number_t *number);
    void (*destroy_scope_payload)(void *payload);
    number_t *(*clone)(const number_t *number);
    number_t *(*const_prec)(const number_t *number, size_t precision_bits);
    string_t *(*to_text)(const number_t *number);
    bool (*is_immortal)(const number_t *number);
    bool (*immortal_id)(const number_t *number, number_const_id_t *id_out);
    bool (*is_real)(const number_t *number);
    bool (*is_zero)(const number_t *number);
    bool (*is_one)(const number_t *number);
    bool (*is_finite)(const number_t *number);
    bool (*is_nan)(const number_t *number);
    bool (*is_inf)(const number_t *number);
    bool (*eq_same)(const number_t *a, const number_t *b);
    bool (*eq_same_tol)(const number_t *a, const number_t *b);
    int (*cmp_same)(const number_t *a, const number_t *b);
    number_t (*const_like)(const number_t *like, number_const_id_t id);
    number_t (*imag_const_like)(const number_t *like, number_const_id_t id);
    string_t *(*format_inexact_text)(const number_t *number, bool scientific, int precision);
    int (*set_precision)(number_t *number, size_t precision_bits);
    size_t (*get_precision)(const number_t *number);
    size_t (*get_effective_precision)(const number_t *number);
    long (*get_exponent2)(const number_t *number);
    double (*to_double)(const number_t *number);
    qfloat_t (*to_qfloat)(const number_t *number);
    bool (*is_integer)(const number_t *number);
    size_t (*get_mantissa_bits)(const number_t *number);
    bool (*get_mantissa_u64)(const number_t *number, uint64_t *out);
    int (*sign)(const number_t *number);
    number_t *(*neg)(const number_t *number);
    number_t *(*abs_value)(const number_t *number);
    number_t *(*inv)(const number_t *number);
    number_t *(*conj_value)(const number_t *number);
    number_t *(*real_part)(const number_t *number);
    number_t *(*imag_part)(const number_t *number);
    number_t *(*arg_value)(const number_t *number);
    number_t *(*pow_int)(const number_t *number, int exponent);
    number_t *(*mul_pow10_value)(const number_t *number, int exponent10);
    number_t *(*ldexp_value)(const number_t *number, int exponent2);
    number_t *(*floor_value)(const number_t *number);
    int (*sincos_value)(const number_t *number, number_t *sin_out, number_t *cos_out);
    int (*sinhcosh_value)(const number_t *number, number_t *sinh_out, number_t *cosh_out);
    number_t *(*add_same)(const number_t *a, const number_t *b);
    number_t *(*sub_same)(const number_t *a, const number_t *b);
    number_t *(*mul_same)(const number_t *a, const number_t *b);
    number_t *(*div_same)(const number_t *a, const number_t *b);
    number_t *(*exp_same)(const number_t *number);
    number_t *(*log_same)(const number_t *number);
    number_t *(*sqrt_same)(const number_t *number);
} number_vtable_t;

typedef number_t *(*number_coerce_fn)(const number_t *number);

typedef struct _number_cdouble_t {
    double _Complex value;
    int constant_id;
    bool immortal;
} number_cdouble_t;

/**
 * @brief Private view of the public opaque number storage, with explicit compiler aliasing permission.
 * The handle and this view describe the same bytes. GCC's aliasing attribute preserves reads and writes
 * across that boundary during optimisation, including link-time optimisation; it does not change the ABI.
 */
typedef struct __attribute__((__may_alias__)) _number_private_t {
    number_kind_t kind;
    num_display_t display; /**< Per-handle category, using the existing padding before the payload. */
    union {
        double d;
        number_cdouble_t cd;
        qfloat_t qf;
        qcomplex_t qc;
        struct _number_mpz_t *mpz;
        struct _number_mpq_t *mpq;
        struct _number_mpfr_t *mpfr;
        struct _complex_t *cx;
    } value;
} number_private_t;

typedef struct _complex_t {
    int constant_id;
    size_t precision_bits;
    number_t real;
    number_t imag;
    bool mpc_cache_valid;
    mpc_t mpc_cache;
} complex_t;

typedef enum _number_binary_op_t { 
    NUMBER_OP_ADD, 
    NUMBER_OP_SUB, 
    NUMBER_OP_MUL, 
    NUMBER_OP_DIV 
} number_binary_op_t;

typedef struct _number_mpfr_t {
    number_const_id_t constant_id;
    bool immortal;
    bool initialised;
    /** Whether the named constant has been certified at the current binary precision. */
    bool constant_cache_valid;
    mpfr_t value;
    /** Optional exact coefficient of π, owned by this value; NULL for ordinary floating-point values. */
    mpq_ptr pi_multiple;
    /** Whether the rounded π-multiple cache is current at value's stored precision. */
    bool pi_cache_valid;
} number_mpfr_t;

/**
 * @brief Read the intrinsic exact π coefficient of a real value, without numerical inference.
 * @param number Borrowed number, which may be an immortal or materialised constant.
 * @param[out] coefficient Initialised caller-owned GMP rational destination.
 * @return True for a recognised π multiple; false leaves coefficient unspecified. No ownership transfers.
 */
bool number_pi_coefficient(const number_t *number, mpq_ptr coefficient);

/**
 * @brief Construct a real value retaining an exact rational multiple of π.
 * @param coefficient Borrowed canonical rational coefficient.
 * @param bits Requested numerical precision for an owned result.
 * @return Existing immortal constant where available, otherwise an owned MPFR value; NaN on allocation failure.
 * Release owned results with num_destroy(). The coefficient is copied and no calculation history is retained.
 */
number_t number_from_pi_coefficient(mpq_srcptr coefficient, size_t bits);

/**
 * @brief Preserve π identity through eligible real arithmetic.
 * @param a Borrowed left operand.
 * @param b Borrowed right operand.
 * @param op Arithmetic operation.
 * @param[out] out Result, written only when the exact identity applies; release with num_destroy().
 * @return True when handled, including allocation failure as NaN; false selects ordinary numeric dispatch.
 */
bool number_pi_binary(const number_t *a, const number_t *b, number_binary_op_t op, number_t *out);

/**
 * @brief Return exact special-angle sine and/or cosine from intrinsic number identity.
 * @param number Borrowed real angle in radians.
 * @param[out] sine Optional result destination; release with num_destroy().
 * @param[out] cosine Optional result destination, distinct from sine; release with num_destroy().
 * @return True for a recognised angle; false leaves destinations unchanged. No approximate matching occurs.
 */
bool number_pi_sincos(const number_t *number, number_t *sine, number_t *cosine);

typedef struct _number_mpz_t {
    number_const_id_t constant_id;
    bool immortal;
    bool initialised;
    mpz_t value;
} number_mpz_t;

typedef struct _number_mpq_t {
    number_const_id_t constant_id;
    bool immortal;
    bool initialised;
    mpq_t value;
} number_mpq_t;

extern const number_math_family_t number_math_family_binary_table[][NUMBER_MATH_COMPLEX + 1];
extern const number_kind_t number_math_family_target_kind_table[];
/* Concrete backend vtables (defined in number_vtables.c). */
extern const number_vtable_t number_double_vt;
extern const number_vtable_t number_qfloat_vt;
extern const number_vtable_t number_qcomplex_vt;
extern const number_vtable_t number_mpz_vt;
extern const number_vtable_t number_mpq_vt;
extern const number_vtable_t number_mpfr_vt;
extern const number_vtable_t number_cdouble_vt;
extern const number_vtable_t number_complex_vt;
/* Backend vtable registry (defined in number_vtables.c). */
extern const number_vtable_t *const number_dispatch[];
extern const size_t number_dispatch_count;
extern size_t number_default_precision_bits;

number_t *number_wrap_complex(complex_t *value);
number_t number_take_mpz(number_mpz_t *value);

/**
 * @brief Copy an integral numerical input into an initialised exact integer.
 * @param number Borrowed real input, never modified or retained.
 * @param out Initialised caller-owned GMP integer, written on success.
 * @return true for supported exact integral values; false for invalid, inexact, non-real or fractional inputs.
 * The caller clears out with mpz_clear(). Independent inputs/outputs may be used concurrently.
 */
bool number_get_exact_integer_mpz(number_t number, mpz_t out);

/**
 * @brief Capture an independently owned copy of a native exact integer.
 * @param value Borrowed initialised GMP integer; not modified or retained.
 * @return Owned exact number, or NaN on allocation failure; release with num_destroy().
 * The input may be cleared immediately afterwards. Independent calls are reentrant.
 */
number_t number_from_mpz_value(mpz_srcptr value);
number_t number_take_mpq(number_mpq_t *value);
number_t number_take_mpfr(number_mpfr_t *value);
number_t number_complex_component_from_number(const number_t *value, size_t precision_bits);
complex_t *number_complex_create(number_t real, number_t imag);
complex_t *number_complex_clone(const complex_t *value);
complex_t *number_complex_create_from_qcomplex(qcomplex_t value, size_t precision_bits);
const number_t *number_complex_real_ref(const complex_t *value);
const number_t *number_complex_imag_ref(const complex_t *value);
number_const_id_t number_complex_const_id(const complex_t *value);

static inline number_private_t *number_impl(number_t *number) { return (number_private_t *)number; }

static inline const number_private_t *number_impl_const(const number_t *number) {
    return (const number_private_t *)number;
}

static inline bool number_is_valid_value(const number_t *number) {
    return number != NULL && number_impl_const(number)->kind != NUMBER_INVALID;
}

const number_vtable_t *number_vt(const number_t *number);
number_kind_t number_kind_value(const number_t *number);
bool number_same_kind_value(const number_t *a, const number_t *b);
number_math_family_t number_math_family_value(const number_t *number);
number_math_family_t number_math_family_binary(number_math_family_t a, number_math_family_t b);

static inline number_kind_t number_math_family_target_kind(number_math_family_t family) {
    return (unsigned)family <= NUMBER_MATH_COMPLEX ? number_math_family_target_kind_table[family] : NUMBER_INVALID;
}

qfloat_t number_value_to_qfloat(const number_t *number);
qcomplex_t number_value_to_qcomplex(const number_t *number);

number_t number_invalid(void);

/**
 * @brief Evaluate a guarded numerical second zeta derivative for inverse calculus.
 * @param[in] x Borrowed finite scalar away from one; unchanged.
 * @return Owned value at the operand's precision, released with num_destroy(), or NaN on invalid input,
 * stopped work or forward-evaluation failure. Supports at most 32768 bits and preserves global precision.
 */
number_t number_zeta_second_derivative(number_t x);
bool num_is_immortal(number_t number);
bool num_get_small_rational(number_t number, long *numerator, long *denominator);

/**
 * @brief Extract an exact numerator and positive square root of a non-unit square denominator.
 * @param number Borrowed rational value; approximate values are rejected.
 * @param numerator Initialised owned output; unchanged on failure.
 * @param denominator_root Distinct initialised owned output; unchanged on failure.
 * @return True on success. Release both successful outputs with num_destroy.
 */
bool num_extract_square_denominator(number_t number, number_t *numerator, number_t *denominator_root);

bool num_is_inexact_real_backend(number_t number);
number_t num_as_inexact_real_prec(number_t number, size_t precision_bits);
number_t number_take(number_t *boxed_number);
number_t *number_box_value(number_t value);
char *number_strdup(const char *text);
char *number_cstring_from_text(string_t *text);
void number_box_free(number_t *number);
void number_assign(number_t *dst, number_t value);
void number_scope_register_value(const number_t *number);

/**
 * @brief Transfer an internal temporary into the caller's numerical scope.
 * @param scope Address of the active internal scope; cleared after leaving it.
 * @param result Result owned by that scope, to preserve across its cleanup.
 * @return Live result registered with the caller's scope, or explicitly owned if none is active.
 */
number_t number_scope_result(num_scope_t **scope, number_t result);

int number_scope_unregister_value(const number_t *number);
num_scope_t *number_scope_suspend(void);
void number_scope_resume(num_scope_t *scope);
void num_scope_resume_cleanup(num_scope_t **scope);

#define NUM_SCOPE_SUSPEND(name)                                                                                        \
    __attribute__((cleanup(num_scope_resume_cleanup))) num_scope_t *(name) = number_scope_suspend()

string_t *number_format_double_text(const number_t *number, bool scientific, int precision);
string_t *number_format_cdouble_text(const number_t *number, bool scientific, int precision);
string_t *number_format_qfloat_text(const number_t *number, bool scientific, int precision);
string_t *number_format_qcomplex_text(const number_t *number, bool scientific, int precision);
string_t *number_format_mpfr_text(const number_t *number, bool scientific, int precision);
string_t *number_format_complex_text(const number_t *number, bool scientific, int precision);
char *number_to_cstring(const number_t *number);
number_t *number_wrap_double(double value);
number_t *number_wrap_cdouble(double _Complex value);
number_t *number_wrap_qfloat(qfloat_t value);
number_t *number_wrap_qcomplex(qcomplex_t value);
number_t *number_wrap_mpz(number_mpz_t *value);
number_t *number_wrap_mpq(number_mpq_t *value);
number_t *number_wrap_mpfr(number_mpfr_t *value);
number_t *number_wrap_complex_parts(number_t real, number_t imag);
number_mpz_t *number_mpz_from_const_id(number_const_id_t id);
number_mpz_t *number_mpz_new(void);
number_mpz_t *number_mpz_from_long(long value);
number_mpz_t *number_mpz_from_mpz(mpz_srcptr value);
number_mpz_t *number_mpz_from_text(const string_t *text);
number_mpz_t *number_mpz_clone(const number_mpz_t *value);
void number_mpz_free(number_mpz_t *value);
int number_mpz_ensure(const number_mpz_t *value);
mpz_srcptr number_mpz_value(const number_mpz_t *value);
string_t *number_mpz_to_text(const number_mpz_t *value);
bool number_mpz_get_long(const number_mpz_t *value, long *out);
size_t number_mpz_bit_length(const number_mpz_t *value);
int number_mpz_cmp(const number_mpz_t *a, const number_mpz_t *b);
bool number_mpz_is_zero(const number_mpz_t *value);
bool number_mpz_is_negative(const number_mpz_t *value);
number_mpq_t *number_mpq_from_const_id(number_const_id_t id);
number_mpq_t *number_mpq_new(void);
number_mpq_t *number_mpq_from_frac_long(long numerator, long denominator);
number_mpq_t *number_mpq_from_mpq(mpq_srcptr value);
number_mpq_t *number_mpq_from_text(const string_t *text);
number_mpq_t *number_mpq_clone(const number_mpq_t *value);
void number_mpq_free(number_mpq_t *value);
int number_mpq_ensure(const number_mpq_t *value);
mpq_srcptr number_mpq_value(const number_mpq_t *value);
string_t *number_mpq_to_text(const number_mpq_t *value);

/**
 * @brief Render a borrowed exact rational as a whole part followed by a proper Unicode fraction.
 * @param value Borrowed rational, including an immortal constant; never modified or released.
 * @return Owned UTF-8 text released with string_free(), or NULL on invalid input or allocation failure.
 * Proper fractions retain their ordinary glyph or stacked spelling; integers omit the fractional part.
 * A negative sign applies to the complete mixed number. No working-precision limit or numeric rounding is used.
 */
string_t *number_mpq_to_mixed_text(const number_mpq_t *value);

bool number_mpq_get_small_fraction(const number_mpq_t *value, long *numerator, long *denominator);
int number_mpq_cmp(const number_mpq_t *a, const number_mpq_t *b);
bool number_mpq_is_zero(const number_mpq_t *value);
bool number_mpq_is_one(const number_mpq_t *value);
bool number_mpq_is_integer(const number_mpq_t *value);
bool number_mpq_is_negative(const number_mpq_t *value);
number_mpfr_t *number_mpfr_new_prec(size_t precision_bits);
/**
 * @brief Enclose a named real constant using outward rounding at each endpoint's precision.
 * @param[out] lower Initialised MPFR destination for a lower bound; remains caller-owned.
 * @param[out] upper Initialised MPFR destination for an upper bound; remains caller-owned.
 * @param[in] id Retained identity of the mathematical constant.
 * @return True on success, or false for an unsupported identity; destinations are then unchanged.
 */
bool number_mpfr_const_bounds(mpfr_ptr lower, mpfr_ptr upper, number_const_id_t id);

/**
 * @brief Render one endpoint of an enclosing constant interval.
 * @param[in] value Borrowed endpoint, valid only during the callback.
 * @param[in] rounding Outward rounding direction for any intermediate decimal conversion.
 * @param[in,out] context Borrowed renderer-specific state; the callback must not retain value.
 * @param[out] stable Set false when interval-dependent section selection is unresolved; initially true.
 * @return Owned text released with string_free(), or NULL on allocation or rendering failure.
 */
typedef string_t *(*number_constant_render_fn)(mpfr_srcptr value, mpfr_rnd_t rounding, void *context, bool *stable);

/**
 * @brief Render a named real constant only after its enclosing endpoints give identical text.
 * @param[in] id Retained mathematical constant identity; finite real constants only.
 * @param[in] precision Initial binary working precision, at least MPFR_PREC_MIN.
 * @param[in] render Monotone numeric renderer; any narrowed section-selection values must agree on both endpoints.
 * @param[in,out] context Borrowed renderer state, passed unchanged to render.
 * @return Owned certified text released with string_free(), or NULL on failure or precision exhaustion.
 * Scratch intervals are local. The stored approximation and process default precision are unchanged.
 */
string_t *number_constant_format(number_const_id_t id, mpfr_prec_t precision,
                                number_constant_render_fn render, void *context);

/**
 * @brief Correctly round a named constant to the destination's binary precision.
 * @param[out] out Initialised caller-owned MPFR destination; composite formulas use certified enclosures.
 * @param[in] id Mathematical identity to materialise.
 * @return Zero on success; minus one for an unsupported identity or exhausted MPFR precision.
 * A supported constant becomes NaN if certification cannot complete. No approximate fallback is returned.
 */
int number_mpfr_set_const_id(mpfr_ptr out, number_const_id_t id);

number_mpfr_t *number_mpfr_from_const_id(number_const_id_t id, size_t precision_bits);
number_mpfr_t *number_mpfr_from_double(double value, size_t precision_bits);
number_mpfr_t *number_mpfr_from_qfloat(qfloat_t value, size_t precision_bits);
number_mpfr_t *number_mpfr_from_mpfr(mpfr_srcptr value, size_t precision_bits);
number_mpfr_t *number_mpfr_from_text(const string_t *text, size_t precision_bits);
number_mpfr_t *number_mpfr_clone(const number_mpfr_t *value);
void number_mpfr_free(number_mpfr_t *value);
int number_mpfr_ensure(const number_mpfr_t *value, size_t precision_bits);
mpfr_srcptr number_mpfr_value(const number_mpfr_t *value);
const complex_t *number_complex_value(const number_t *number);
int number_complex_get_mpc(mpc_t out, const complex_t *value, size_t precision_bits);
number_t *number_wrap_complex_mpc(mpc_srcptr value, size_t precision_bits);
void number_complex_clear_mpc_cache(complex_t *value);
int number_complex_set_mpc_cache_from_mpc(complex_t *value, mpc_srcptr source, size_t precision_bits);
bool number_eq_same_tol_with_precision(const number_t *a, const number_t *b, size_t precision_bits);
number_kind_t number_common_kind(const number_t *a, const number_t *b, number_binary_op_t op);
number_t *number_coerce(const number_t *number, number_kind_t target_kind);
bool number_matches_value(const number_t *reference, const number_t *target);
qfloat_t number_const_qfloat(number_const_id_t id);
qcomplex_t number_const_qcomplex(number_const_id_t id);
number_t number_const_mpfr_exact(number_const_id_t id);
bool number_const_has_double(number_const_id_t id);
double number_const_double_value(number_const_id_t id);
bool number_const_has_cdouble(number_const_id_t id);
double _Complex number_const_cdouble_value(number_const_id_t id);
bool number_const_has_ldexp(number_const_id_t id);
int number_const_ldexp_value(number_const_id_t id);
void number_constants_shutdown(void);

/** @brief Borrow an exact SI-valued physical constant's integer-ratio definition, or NULL. */
const char *number_physical_exact_source(number_const_id_t id);

/** @brief Clear lazy physical-constant storage at the normal numeric shutdown boundary. */
void number_physical_constants_shutdown(void);
number_t number_create_exact_mpfr_long_prec(long value, size_t precision_bits);
number_t number_create_exact_mpfr_dyadic_prec(long numerator, int exponent2, size_t precision_bits);
number_t number_const_return_like(const number_t *like, number_const_id_t id);

/**
 * @brief Negate a constant using the input's representation and ordinary temporary ownership.
 * @param like Borrowed representation and precision exemplar; not modified or retained.
 * @param id Constant to materialise and negate.
 * @return Live value registered with the caller's numerical scope, or caller-owned when no scope is active.
 * Invalid constants and allocation failures return an invalid value. Release unscoped results with num_destroy().
 */
number_t number_neg_const_return_like(const number_t *like, number_const_id_t id);

number_t number_imag_const_return_like(const number_t *like, number_const_id_t id);
number_t number_const_like(const number_t *like, number_const_id_t id);

/* Widest cylindrical input precision, treating exact complex components like exact real inputs. */
size_t number_cylindrical_precision(number_t order, number_t argument);

/**
 * @brief Evaluate principal Bessel J through the shared guarded complex cylinder series.
 * @param[in] order Borrowed real or complex order, retained at its effective precision.
 * @param[in] argument Borrowed argument; the negative real axis uses its upper-bank value.
 * @return Owned value released with num_destroy(), or NaN outside the supported range or on unresolved cancellation.
 * Inputs remain caller-owned. Magnitudes above 1000 or work precision above 65536 bits are unsupported.
 */
number_t number_bessel_J_complex(number_t order, number_t argument);

/**
 * @brief Evaluate complex erf using a guarded entire series, or MPFR on the real axis.
 * @param[out] out Initialised complex destination whose precision selects accuracy; may alias input.
 * @param[in] input Borrowed argument, valid throughout the call.
 * @param[in] rounding Final output rounding mode.
 * @return Zero after resolved evaluation, or -1 with NaN for an unsupported range or exhausted guard.
 * All MPC storage remains caller-owned; complex magnitudes above 140 or work precision above 65536 are unsupported.
 */
int number_mpc_erf(mpc_ptr out, mpc_srcptr input, mpc_rnd_t rounding);

/**
 * @brief Evaluate complex erfc with extra precision to preserve complementary cancellation.
 * @param[out] out Initialised destination selecting accuracy; may alias input.
 * @param[in] input Borrowed argument; real values use MPFR's complementary implementation directly.
 * @param[in] rounding Final output rounding mode.
 * @return Zero on resolved evaluation, or -1 with NaN outside the supported complex range or numerical guards.
 * Inputs remain caller-owned. The same work and magnitude limits apply as for number_mpc_erf().
 */
int number_mpc_erfc(mpc_ptr out, mpc_srcptr input, mpc_rnd_t rounding);

/**
 * @brief Evaluate the Gaussian cumulative distribution as erfc(-input/sqrt(2))/2.
 * @param[out] out Initialised destination selecting accuracy; may alias input.
 * @param[in] input Caller-owned argument, valid throughout this call.
 * @param[in] rounding Final output rounding mode.
 * @return Zero on resolved evaluation; -1 with NaN on an exhausted error-function guard.
 * The caller retains and clears both MPC operands. No shared mutable state is used.
 */
int number_mpc_normal_cdf(mpc_ptr out, mpc_srcptr input, mpc_rnd_t rounding);

/**
 * @brief Evaluate the analytic Gaussian log density with guarded complex arithmetic.
 * @param[out] out Initialised destination selecting accuracy; may alias input.
 * @param[in] input Caller-owned argument, valid throughout this call.
 * @param[in] rounding Final output rounding mode.
 * @return Zero; non-finite arithmetic follows MPC's NaN/infinity conventions.
 * The caller retains and clears both operands. No shared mutable state is used.
 */
int number_mpc_normal_logpdf(mpc_ptr out, mpc_srcptr input, mpc_rnd_t rounding);

/**
 * @brief Evaluate the Gaussian density by exponentiating its guarded analytic log density.
 * @param[out] out Initialised destination selecting accuracy; may alias input.
 * @param[in] input Caller-owned argument, valid throughout this call.
 * @param[in] rounding Final output rounding mode.
 * @return Zero; non-finite arithmetic follows MPC's NaN/infinity conventions.
 * The caller retains and clears both operands. No shared mutable state is used.
 */
int number_mpc_normal_pdf(mpc_ptr out, mpc_srcptr input, mpc_rnd_t rounding);

/**
 * @brief Refine inverse erf and verify the defining residual at the destination's precision.
 * @param[out] out Initialised destination, allowed to alias input.
 * @param[in] input Borrowed value; real endpoints -1 and 1 return their signed infinite limits.
 * @param[in] rounding Final output rounding mode.
 * @return Zero after convergence or an exact endpoint; -1 with NaN on unresolved iteration or unsupported work size.
 * No storage escapes and the caller retains every operand. Approximate seeds never limit final precision.
 */
int number_mpc_erfinv(mpc_ptr out, mpc_srcptr input, mpc_rnd_t rounding);

/**
 * @brief Refine inverse erfc directly and check its complementary residual without narrowing precision.
 * @param[out] out Initialised destination, allowed to alias input.
 * @param[in] input Borrowed value; real endpoints 0 and 2 return their signed infinite limits.
 * @param[in] rounding Final output rounding mode.
 * @return Zero after convergence or an endpoint; -1 with NaN on unsupported work or unresolved iteration.
 * All MPC operands remain caller-owned and valid throughout the call.
 */
int number_mpc_erfcinv(mpc_ptr out, mpc_srcptr input, mpc_rnd_t rounding);

/**
 * @brief Replace a real MPFR operand with its precision-preserving inverse erf value.
 * @param[in,out] value Caller-owned initialised operand in [-1,1], overwritten only at its own precision.
 * @return Zero on convergence or an infinite endpoint; -1 with NaN outside the real domain or on failure.
 * The caller remains responsible for clearing value; no shared state or retained pointers are used.
 */
int number_mpfr_erfinv_mut(mpfr_t value);

/**
 * @brief Replace a real MPFR operand with its precision-preserving inverse erfc value.
 * @param[in,out] value Caller-owned initialised operand in [0,2], retaining its precision.
 * @return Zero on convergence or an infinite endpoint; -1 with NaN outside the domain or on unresolved iteration.
 * The caller remains responsible for clearing value; no shared mutable storage is used.
 */
int number_mpfr_erfcinv_mut(mpfr_t value);

/**
 * @brief Evaluate inverse erf for a binary64 argument using a checked libc refinement.
 * @param value Real argument in [-1,1]; endpoints return signed infinity.
 * @return Inverse value, or NaN outside the real domain. No allocation or shared state is retained.
 */
double number_double_erfinv(double value);

/**
 * @brief Evaluate inverse erfc for binary64, preserving subnormal tail probabilities.
 * @param value Real probability in [0,2]; endpoints return signed infinity.
 * @return Inverse value, or NaN outside the real domain. Extreme tails use local MPFR temporaries,
 * which are released before return; independent calls are thread-safe.
 */
double number_double_erfcinv(double value);

/**
 * @brief Evaluate principal complex Lommel s with a guarded power series.
 * @param[out] out Initialised destination, selecting target precision; may alias any input.
 * @param[in] mu Borrowed exponent parameter.
 * @param[in] nu Borrowed Bessel order parameter.
 * @param[in] argument Borrowed argument; the principal power uses the upper bank on the negative real axis.
 * @param[in] rounding Final output rounding mode.
 * @return Zero after convergence; -1 with NaN on poles, unsupported arguments or exhausted accuracy guards.
 * The caller retains and releases all MPC operands; no shared mutable storage is used.
 */
int number_mpc_lommel_S(mpc_ptr out, mpc_srcptr mu, mpc_srcptr nu, mpc_srcptr argument, mpc_rnd_t rounding);

/**
 * @brief Evaluate the argument derivative of principal complex Lommel s using the same convergent series.
 * @param[out] out Initialised destination, selecting target precision; may alias an input.
 * @param[in] mu Borrowed exponent parameter. @param[in] nu Borrowed Bessel order parameter.
 * @param[in] argument Borrowed principal-branch argument.
 * @param[in] rounding Final output rounding mode.
 * @return Zero after convergence; -1 with NaN at undefined limits, poles or exhausted numerical guards.
 * All operands remain caller-owned and valid for the duration of the call.
 */
int number_mpc_lommel_S_derivative(mpc_ptr out, mpc_srcptr mu, mpc_srcptr nu, mpc_srcptr argument,
                                   mpc_rnd_t rounding);

/**
 * @brief Evaluate the convergent Appell F1 series using a total-degree coefficient recurrence.
 * @param[out] out Initialised real destination; its precision selects the requested accuracy and it may alias an input.
 * @param[in] a Borrowed first upper parameter. @param[in] b1 Borrowed first variable's upper parameter.
 * @param[in] b2 Borrowed second variable's upper parameter. @param[in] c Borrowed lower parameter.
 * @param[in] x Borrowed first argument with absolute value below 0.95.
 * @param[in] y Borrowed second argument with absolute value below 0.95.
 * @return Zero after convergence, or -1 with NaN on an unsupported domain, singular denominator or exhausted guard.
 * Evaluation stays in real arithmetic. Shifted parameters preserve every input bit and permitted integer shift;
 * coefficient recurrences are periodically refreshed and directed exponent checks can only delay acceptance.
 * Bounded positive-real-part rising-factorial cases can shorten late coefficient state, propagating directed
 * absolute errors and retrying the full-precision recurrence if its final error check fails. Output precision
 * and distinct borrowed inputs remain unchanged; an aliased destination is written only after evaluation.
 * No ownership transfers; callers initialise and clear their own MPFR values. No shared mutable state is used.
 */
int number_mpfr_appell_F1(mpfr_ptr out, mpfr_srcptr a, mpfr_srcptr b1, mpfr_srcptr b2, mpfr_srcptr c,
                          mpfr_srcptr x, mpfr_srcptr y);

/**
 * @brief Evaluate complex Appell F1 at the destination's precision without nested summation.
 * @param[out] out Initialised complex destination; may alias any input.
 * @param[in] a Borrowed first upper parameter. @param[in] b1 Borrowed first variable's upper parameter.
 * @param[in] b2 Borrowed second variable's upper parameter. @param[in] c Borrowed lower parameter.
 * @param[in] x Borrowed first argument with modulus below 0.95.
 * @param[in] y Borrowed second argument with modulus below 0.95.
 * @param[in] rounding Final output rounding mode; guard calculations use nearest rounding.
 * @return Zero after convergence, or -1 with NaN on an unsupported domain, pole or exhausted numerical guard.
 * Compact dyadic parameters use exact quadratic ratio coefficients with a real denominator; other parameters
 * retain complex division. No input or output precision is narrowed by the compact representation.
 * Bounded positive-real-part rising-factorial cases can shorten late coefficient state under a directed
 * absolute-error check; an unsuccessful check retries full precision before writing an aliased destination.
 * All operands remain caller-owned and valid throughout the call; no internal storage escapes.
 */
int number_mpc_appell_F1(mpc_ptr out, mpc_srcptr a, mpc_srcptr b1, mpc_srcptr b2, mpc_srcptr c,
                         mpc_srcptr x, mpc_srcptr y, mpc_rnd_t rounding);

#endif
