/**
 * @file number_arithmetic_x86_64.s
 * @brief Complete baseline SysV x86-64 arithmetic, logical and sign tail dispatch.
 *
 * The hidden result pointer remains in RDI. Both 24-byte by-value operands
 * remain in their caller-provided stack slots, so the concrete method can write
 * directly into the caller's result without a wrapper frame or handle copies.
 * Every homogeneous integer representation uses its owning row, including heap
 * integers. Mixed primitive and heap integers share the bounded integer row;
 * unsupported or invalid values retain the existing exact C dispatcher.
 * The sign query likewise passes its caller-provided handle directly to the
 * concrete method. Magnitude construction shares C's immutable width and mask
 * tables and captures the final result without intermediate owning handles.
 * A non-zero upper magnitude word proves the U128 row immediately for a positive
 * result. Negative pairs either prove I128 or enter their sole heap promotion;
 * only negative word magnitudes need the smaller signed-width lookup.
 * C static assertions in number_primitive_kernels.c check every encoded offset.
 * Reusable arithmetic validates all three handle addresses before loading their
 * tags. Equal, non-null tags prove the homogeneous row once; mixed values retain
 * the exact C coercion path. No numerical storage policy is duplicated here.
 * Division likewise validates four handle addresses and tags without a stack
 * frame, then passes their known concrete payloads to the existing division
 * column. That method owns zero rejection and exact arithmetic. Mixed types
 * retain the complete portable dispatcher and its conversion scratch frame.
 * Exact quotients recover bounded native digits before checking their complete
 * product; validated heap views enter the shared checked quotient kernels.
 * Unsigned native dividends also share the checked word-quotient path with
 * positive one-word heap divisors, without constructing conversion views.
 * Odd word divisors use an integer reciprocal and verify both product words;
 * even divisors retain hardware division and its exact remainder check.
 * Sequence entry points forward their original result slot without C structure
 * copies. Non-negative word construction directly selects its three bounded
 * width rows; the registered representation and canonical policy are unchanged.
 * Native long constructors share a frame-free entry, retaining direct short
 * captures and the same canonical signed-boundary and magnitude policy.
 * Owning finite division forwards its original operands directly to the finite
 * column. Wide integer division by a primitive forwards borrowed handles to its exact
 * quotient/reduction method; other exact/mixed division retains the complete C fallback. The root entry
 * likewise forwards the original value to its finite owner or general family,
 * without inheriting the latter's conversion scratch or duplicating arithmetic.
 * Unsigned native residue-symbol arguments reach the existing reciprocity
 * kernels directly; signed, even and wide cases retain the complete C policy.
 * Decimal scaling forwards its original handle and signed exponent to the concrete column without
 * a wrapper frame. Exact/invalid inputs keep the complete portable fallback; zero exponents share
 * the existing clone entry. Cartesian publication uses register-held ownership outside scopes and
 * the original C registration fallback inside them. Numerical policy and hardening flags stay unchanged.
 * Public shifts prove integer storage once and preserve the original by-value argument slots for
 * concrete dispatch. Positive right division queries the concrete sign once; negative magnitudes
 * and converted real values retain the complete truncation fallback.
 * Short integer conversion indexes four exact extension instructions directly; these complete
 * values fit binary64 in every hardware rounding mode. Wider and non-integer values retain C policy.
 * Ordinary real reciprocals and squares forward the caller's result slot and borrowed handle directly to
 * the floating owner. Display wrappers, exact values and Cartesian inputs retain their C policy.
 */
    .text

    /* Native leaf paths address private registry objects directly; they are not interposable public API. */
    .hidden number_numz_backend
    .hidden number_numq_backend
    .hidden number_numf_backend
    .hidden number_numc_backend
    .hidden number_primitive_backends
    .hidden number_primitive_masks
    .hidden number_primitive_widths
    .hidden num_display_clone
    .hidden numz_dense_bit_plans
    .hidden numz_divexact_checked_owned
    .hidden numz_divexact_span_owned_fallback
    .hidden numz_odd_inverse_bytes
    .hidden numz_positive_bit_methods
    .hidden numz_words_square_four

    .p2align 4
    .hidden num_primitive_divmod_fallback
    .globl num_primitive_divmod
    .type num_primitive_divmod, @function
num_primitive_divmod:
    .cfi_startproc
    endbr64
    testq %rdi, %rdi
    jz .Ldivision_invalid
    testq %rsi, %rsi
    jz .Ldivision_invalid
    testq %rdx, %rdx
    jz .Ldivision_invalid
    testq %rcx, %rcx
    jz .Ldivision_invalid
    cmpq %rdx, %rcx
    je .Ldivision_invalid
    movq 16(%rdi), %rax
    testq %rax, %rax
    jz .Ldivision_invalid
    movq 16(%rsi), %r8
    testq %r8, %r8
    jz .Ldivision_invalid
    movq 16(%rdx), %r9
    testq %r9, %r9
    jz .Ldivision_invalid
    movq 16(%rcx), %r10
    testq %r10, %r10
    jz .Ldivision_invalid
    cmpq %rax, %r8
    jne num_primitive_divmod_fallback
    cmpb $0, 37(%rax)
    je .Ldivision_heap
    cmpb $0, 37(%r9)
    je num_primitive_divmod_fallback
    cmpb $0, 37(%r10)
    je num_primitive_divmod_fallback
    jmp *240(%rax)
.Ldivision_heap:
    cmpq %rax, %r9
    jne num_primitive_divmod_fallback
    cmpq %rax, %r10
    jne num_primitive_divmod_fallback
    movq (%rdx), %r9
    cmpq (%rcx), %r9
    je .Ldivision_invalid
    movq %r9, %rdx
    movq (%rcx), %rcx
    movq (%rdi), %rdi
    movq (%rsi), %rsi
    jmp *240(%rax)
.Ldivision_invalid:
    xorl %eax, %eax
    ret
    .cfi_endproc
    .size num_primitive_divmod, .-num_primitive_divmod

    /* Capture an unsigned magnitude and requested sign directly in the owning
     * return slot. The C selector supplies these same width and mask tables.
     * The sole heap case is a negative magnitude above 2^127; its two words
     * already occupy the explicit destination constructor's argument registers. */
    .p2align 4
    .hidden number_primitive_widths
    .hidden number_primitive_masks
    .hidden number_primitive_backends
    .hidden numz_owned_negative_pair
    .p2align 4
    .globl num_integer_from_u128
    .type num_integer_from_u128, @function
num_integer_from_u128:
    .cfi_startproc
    endbr64
    testb %cl, %cl
    jnz .Lcapture_negative_magnitude
    testq %rdx, %rdx
    jz num_integer_from_u64
    jmp .Lcapture_unsigned_pair

    /* This secondary entry shares the ordinary capture body and unwind frame;
     * callers that already selected a negative sign avoid the generic selector. */
    .p2align 4
    .globl num_integer_from_negative_u128
    .hidden num_integer_from_negative_u128
    .type num_integer_from_negative_u128, @function
num_integer_from_negative_u128:
    endbr64
.Lcapture_negative_magnitude:
    testq %rdx, %rdx
    jz .Lcapture_negative_word
    /* A non-zero upper word proves I128 when the subtract-one bound fits;
     * otherwise the magnitude needs the sole negative pair promotion. */
    movq %rsi, %r8
    movq %rdx, %r9
    subq $1, %r8
    sbbq $0, %r9
    js numz_owned_negative_pair
    negq %rsi
    adcq $0, %rdx
    negq %rdx
    leaq number_primitive_backends+7*256(%rip), %r9
    jmp .Lcapture_pair_publish
.Lcapture_unsigned_pair:
    leaq number_primitive_backends+6*256(%rip), %r9
.Lcapture_pair_publish:
    movq %rsi, (%rdi)
    movq %rdx, 8(%rdi)
    movq %r9, 16(%rdi)
    movq %rdi, %rax
    ret
.Lcapture_negative_word:
    testq %rsi, %rsi
    jz num_integer_from_u64
    leaq -1(%rsi), %r8
    testq %r8, %r8
    jz .Lcapture_zero_bits
    bsrq %r8, %r8
    incq %r8
    jmp .Lcapture_width
.Lcapture_zero_bits:
    xorl %r8d, %r8d
.Lcapture_width:
    incq %r8
    leaq number_primitive_widths(%rip), %r9
    movl (%r9,%r8,4), %eax
    subl $1, %eax
    negq %rsi
    sbbq %rdx, %rdx
.Lcapture_pattern:
    movq %rax, %r11
    shlq $8, %r11
    leaq number_primitive_backends(%rip), %r9
    addq %r11, %r9
    shlq $4, %rax
    leaq number_primitive_masks(%rip), %r8
    andq (%r8,%rax), %rsi
    andq 8(%r8,%rax), %rdx
    movq %rsi, (%rdi)
    movq %rdx, 8(%rdi)
    movq %r9, 16(%rdi)
    movq %rdi, %rax
    ret
    .cfi_endproc
    .size num_integer_from_u128, .-num_integer_from_u128
    .size num_integer_from_negative_u128, .-num_integer_from_negative_u128

    .p2align 4
    .globl num_integer_from_u64
    .hidden num_integer_from_u64
    .type num_integer_from_u64, @function
num_integer_from_u64:
    .cfi_startproc
    endbr64
    movq %rsi, %rax
    shrq $32, %rax
    jnz .Lcapture_unsigned_long_word
    leaq number_primitive_backends(%rip), %rax
    leaq number_primitive_backends+2*256(%rip), %rdx
    cmpq $65535, %rsi
    cmovaq %rdx, %rax
    jmp .Lcapture_unsigned_word_store
.Lcapture_unsigned_long_word:
    leaq number_primitive_backends+4*256(%rip), %rax
.Lcapture_unsigned_word_store:
    movq %rsi, (%rdi)
    movq $0, 8(%rdi)
    movq %rax, 16(%rdi)
    movq %rdi, %rax
    ret
    .cfi_endproc
    .size num_integer_from_u64, .-num_integer_from_u64

/* Native long capture shares the canonical magnitude policy without a C return frame. */
.p2align 4
.globl num_create_from_long
.type num_create_from_long, @function
.globl num_primitive_from_long
.hidden num_primitive_from_long
.type num_primitive_from_long, @function
num_create_from_long:
num_primitive_from_long:
    .cfi_startproc
    endbr64
    cmpq $65535, %rsi
    jbe .Llong_unsigned_short
    leaq 32768(%rsi), %rax
    cmpq $32767, %rax
    jbe .Llong_signed_short
    testq %rsi, %rsi
    jns num_integer_from_u64
    negq %rsi
    xorl %edx, %edx
    jmp num_integer_from_negative_u128
.Llong_unsigned_short:
    leaq number_primitive_backends(%rip), %rax
    jmp .Llong_short_store
.Llong_signed_short:
    movzwl %si, %esi
    leaq number_primitive_backends+256(%rip), %rax
.Llong_short_store:
    movq %rsi, (%rdi)
    movq $0, 8(%rdi)
    movq %rax, 16(%rdi)
    movq %rdi, %rax
    ret
    .cfi_endproc
.size num_create_from_long, .-num_create_from_long
.size num_primitive_from_long, .-num_primitive_from_long

/* An odd unsigned denominator shares the native Jacobi/Kronecker kernel without borrowed-view frames. */
    .hidden num_jacobi_fallback
    .hidden num_kronecker_fallback
    .p2align 4
    .globl num_jacobi
    .type num_jacobi, @function
num_jacobi:
    .cfi_startproc
    endbr64
    leaq num_jacobi_fallback(%rip), %r11
    jmp .Lunsigned_residue
    .cfi_endproc
    .size num_jacobi, .-num_jacobi

    .p2align 4
    .globl num_kronecker
    .type num_kronecker, @function
num_kronecker:
    .cfi_startproc
    endbr64
    leaq num_kronecker_fallback(%rip), %r11
.Lunsigned_residue:
    movq 24(%rsp), %rax
    movq 48(%rsp), %rcx
    testq %rax, %rax
    jz .Lresidue_fallback
    testq %rcx, %rcx
    jz .Lresidue_fallback
    /* Adjacent primitive/signed bytes prove an unsigned primitive in one read. */
    cmpw $1, 37(%rax)
    jne .Lresidue_fallback
    cmpw $1, 37(%rcx)
    jne .Lresidue_fallback
    testb $1, 32(%rsp)
    jz .Lresidue_fallback
    movq 8(%rsp), %rdi
    movq 16(%rsp), %rsi
    movq 32(%rsp), %rdx
    movq 40(%rsp), %rcx
    movq %rsi, %rax
    orq %rcx, %rax
    jz .Lresidue_word
    xorl %r8d, %r8d
    jmp numz_jacobi_pair_native
.Lresidue_word:
    movq %rdx, %rsi
    xorl %edx, %edx
    jmp numz_jacobi_word_native
.Lresidue_fallback:
    jmp *%r11
    .cfi_endproc
    .size num_kronecker, .-num_kronecker

    .p2align 4
    .globl num_sign
    .type num_sign, @function
num_sign:
    .cfi_startproc
    endbr64
    movq 24(%rsp), %rax
    testq %rax, %rax
    jz .Lsign_invalid
    leaq 8(%rsp), %rdi
    jmp *184(%rax)
.Lsign_invalid:
    xorl %eax, %eax
    ret
    .cfi_endproc
    .size num_sign, .-num_sign

    .p2align 4
    .hidden num_mul_pow10_fallback
    .globl num_mul_pow10
    .type num_mul_pow10, @function
num_mul_pow10:
    .cfi_startproc
    endbr64
    movq 24(%rsp), %rax
    testq %rax, %rax
    jz .Ldecimal_scale_general
    testl %esi, %esi
    jz num_clone
    cmpb $0, 36(%rax)
    jne .Ldecimal_scale_general
    jmp *248(%rax)
.Ldecimal_scale_general:
    jmp num_mul_pow10_fallback
    .cfi_endproc
    .size num_mul_pow10, .-num_mul_pow10

    .p2align 4
    .hidden num_complex_decimal_scale
    .hidden numc_scale_decimal
    .hidden num_complex_publish
    .globl num_complex_decimal_scale
    .type num_complex_decimal_scale, @function
num_complex_decimal_scale:
    .cfi_startproc
    endbr64
    pushq %r12
    .cfi_adjust_cfa_offset 8
    .cfi_offset %r12, -16
    movq %rdi, %r12
    movq 16(%rsp), %rdi
    call numc_scale_decimal
    testq %rax, %rax
    jz .Ldecimal_scale_invalid
    movq num_scope_current@gottpoff(%rip), %rdx
    cmpq $0, %fs:(%rdx)
    jne .Ldecimal_scale_scoped
    movq %rax, (%r12)
    movq $0, 8(%r12)
    leaq number_numc_backend(%rip), %rdx
    movq %rdx, 16(%r12)
    jmp .Ldecimal_scale_return
.Ldecimal_scale_invalid:
    pxor %xmm0, %xmm0
    movups %xmm0, (%r12)
    movq $0, 16(%r12)
    jmp .Ldecimal_scale_return
.Ldecimal_scale_scoped:
    movq %r12, %rdi
    movq %rax, %rsi
    call num_complex_publish
.Ldecimal_scale_return:
    movq %r12, %rax
    popq %r12
    .cfi_adjust_cfa_offset -8
    .cfi_restore %r12
    ret
    .cfi_endproc
    .size num_complex_decimal_scale, .-num_complex_decimal_scale

    .p2align 4
    .hidden num_float_divide
    .hidden numq_divide_integer_short
    .hidden num_div_fallback
    .globl num_div
    .type num_div, @function
num_div:
    .cfi_startproc
    endbr64
    movq 24(%rsp), %rax
    leaq number_numf_backend(%rip), %rcx
    cmpq %rcx, %rax
    jne .Lowning_divide_real_rows
    cmpq 48(%rsp), %rax
    jne .Lowning_divide_real_rows
.Lowning_divide_forward:
    leaq 8(%rsp), %rsi
    leaq 32(%rsp), %rdx
    jmp num_float_divide
.Lowning_divide_real_rows:
    testq %rax, %rax
    jz .Lowning_divide_general
    movq 48(%rsp), %rdx
    testq %rdx, %rdx
    jz .Lowning_divide_general
    leaq number_numz_backend(%rip), %rcx
    cmpq %rcx, %rax
    jne .Lowning_divide_float_rows
    cmpb $0, 37(%rdx)
    je .Lowning_divide_general
    leaq num_display_clone(%rip), %rcx
    cmpq %rcx, 160(%rdx)
    je .Lowning_divide_general
    leaq 8(%rsp), %rsi
    leaq 32(%rsp), %rdx
    jmp numq_divide_integer_short
.Lowning_divide_float_rows:
    cmpl $11, 32(%rax)
    jne .Lowning_divide_general
    cmpl $11, 32(%rdx)
    jne .Lowning_divide_general
    leaq num_display_clone(%rip), %rcx
    cmpq %rcx, 160(%rax)
    je .Lowning_divide_general
    cmpq %rcx, 160(%rdx)
    jne .Lowning_divide_forward
.Lowning_divide_general:
    jmp num_div_fallback
    .cfi_endproc
    .size num_div, .-num_div

    .p2align 4
    .hidden num_float_inverse
    .hidden num_inv_fallback
    .globl num_inv
    .type num_inv, @function
num_inv:
    .cfi_startproc
    endbr64
    movq 24(%rsp), %rax
    testq %rax, %rax
    jz .Lowning_inverse_general
    cmpl $11, 32(%rax)
    jne .Lowning_inverse_general
    leaq num_display_clone(%rip), %rsi
    cmpq %rsi, 160(%rax)
    je .Lowning_inverse_general
    leaq 8(%rsp), %rsi
    jmp num_float_inverse
.Lowning_inverse_general:
    jmp num_inv_fallback
    .cfi_endproc
    .size num_inv, .-num_inv

    .p2align 4
    .hidden num_float_square
    .hidden num_sqr_fallback
    .globl num_sqr
    .type num_sqr, @function
num_sqr:
    .cfi_startproc
    endbr64
    movq 24(%rsp), %rax
    testq %rax, %rax
    jz .Lowning_square_general
    cmpl $11, 32(%rax)
    jne .Lowning_square_general
    leaq num_display_clone(%rip), %rsi
    cmpq %rsi, 160(%rax)
    je .Lowning_square_general
    leaq 8(%rsp), %rsi
    jmp num_float_square
.Lowning_square_general:
    jmp num_sqr_fallback
    .cfi_endproc
    .size num_sqr, .-num_sqr

    .p2align 4
    .hidden num_float_square_root
    .hidden num_complex_unary
    .hidden num_numeric_unary
    .globl num_sqrt
    .type num_sqrt, @function
num_sqrt:
    .cfi_startproc
    endbr64
    movq 24(%rsp), %rax
    testq %rax, %rax
    jz .Lowning_sqrt_general
    cmpl $11, 32(%rax)
    je num_float_square_root
    cmpl $12, 32(%rax)
    jne .Lowning_sqrt_general
    movl $26, %esi
    jmp num_complex_unary
.Lowning_sqrt_general:
    movl $26, %esi
    jmp num_numeric_unary
    .cfi_endproc
    .size num_sqrt, .-num_sqrt

    .p2align 4
    .hidden num_float_cube_root
    .globl num_cubrt
    .type num_cubrt, @function
num_cubrt:
    .cfi_startproc
    endbr64
    movq 24(%rsp), %rax
    testq %rax, %rax
    jz .Lowning_cube_general
    cmpl $11, 32(%rax)
    je num_float_cube_root
.Lowning_cube_general:
    movl $27, %esi
    jmp num_numeric_unary
    .cfi_endproc
    .size num_cubrt, .-num_cubrt

    .p2align 4
    .globl num_add
    .type num_add, @function
num_add:
    .cfi_startproc
    endbr64
    movq 24(%rsp), %rax
    testq %rax, %rax
    je .Ladd_general
    cmpq 48(%rsp), %rax
    jne .Ladd_general
    leaq 8(%rsp), %rsi
    leaq 32(%rsp), %rdx
    jmp *0(%rax)
.Ladd_general:
    xorl %ecx, %ecx
    jmp .Lmixed_owned_integer
    .cfi_endproc
    .size num_add, .-num_add

    .p2align 4
    .globl num_sub
    .type num_sub, @function
num_sub:
    .cfi_startproc
    endbr64
    movq 24(%rsp), %rax
    testq %rax, %rax
    je .Lsub_general
    cmpq 48(%rsp), %rax
    jne .Lsub_general
    leaq 8(%rsp), %rsi
    leaq 32(%rsp), %rdx
    jmp *8(%rax)
.Lsub_general:
    movl $1, %ecx
.Lmixed_owned_integer:
    testq %rax, %rax
    jz .Lmixed_owned_general
    movq 48(%rsp), %r8
    testq %r8, %r8
    jz .Lmixed_owned_general
    cmpl $3, %ecx
    je .Lmixed_owned_policy_checked
    leaq num_display_clone(%rip), %r9
    cmpq %r9, 160(%rax)
    je .Lmixed_owned_general
    cmpq %r9, 160(%r8)
    je .Lmixed_owned_general
.Lmixed_owned_policy_checked:
    leaq number_numz_backend(%rip), %r9
    cmpq %r9, %rax
    je .Lmixed_owned_check_right
    cmpq %r9, %r8
    jne .Lmixed_owned_check_both
    movq %rax, %r8
    jmp .Lmixed_owned_check_right
.Lmixed_owned_check_both:
    cmpl $2, %ecx
    je .Lmixed_owned_general
    movl 32(%rax), %r10d
    subl $2, %r10d
    cmpl $7, %r10d
    ja .Lmixed_owned_general
.Lmixed_owned_check_right:
    movl 32(%r8), %r10d
    subl $2, %r10d
    cmpl $7, %r10d
    ja .Lmixed_owned_general
    leaq 8(%rsp), %rsi
    leaq 32(%rsp), %rdx
    jmp *(%r9,%rcx,8)
.Lmixed_owned_general:
    leaq 8(%rsp), %rsi
    leaq 32(%rsp), %rdx
    jmp num_primitive_owned
    .cfi_endproc
    .size num_sub, .-num_sub

    .p2align 4
    .globl num_mul
    .type num_mul, @function
num_mul:
    .cfi_startproc
    endbr64
    movq 24(%rsp), %rax
    testq %rax, %rax
    je .Lmul_general
    cmpq 48(%rsp), %rax
    jne .Lmul_general
    leaq 8(%rsp), %rsi
    leaq 32(%rsp), %rdx
    jmp *16(%rax)
.Lmul_general:
    movl $2, %ecx
    jmp .Lmixed_owned_integer
    .cfi_endproc
    .size num_mul, .-num_mul

    .p2align 4
    .globl num_gcd
    .type num_gcd, @function
num_gcd:
    .cfi_startproc
    endbr64
    movq 24(%rsp), %rax
    testq %rax, %rax
    je .Lgcd_general
    cmpq 48(%rsp), %rax
    jne .Lgcd_general
    leaq 8(%rsp), %rsi
    leaq 32(%rsp), %rdx
    jmp *24(%rax)
.Lgcd_general:
    leaq 8(%rsp), %rsi
    leaq 32(%rsp), %rdx
    movl $3, %ecx
    jmp num_primitive_owned
    .cfi_endproc
    .size num_gcd, .-num_gcd

    /* By-value logical operands stay in their original stack slots. The hidden
     * result pointer and ordinary arguments already match the destination ABI. */
    .p2align 4
    .globl num_bit_and
    .type num_bit_and, @function
num_bit_and:
    .cfi_startproc
    endbr64
    movq 24(%rsp), %rax
    testq %rax, %rax
    jz .Land_general
    cmpq 48(%rsp), %rax
    jne .Land_general
    cmpb $0, 37(%rax)
    jne .Land_general
    leaq 8(%rsp), %rsi
    leaq 32(%rsp), %rdx
    jmp *72(%rax)
.Land_general:
    leaq 8(%rsp), %rsi
    leaq 32(%rsp), %rdx
    xorl %ecx, %ecx
    jmp .Llogical_mixed
    .cfi_endproc
    .size num_bit_and, .-num_bit_and

    .p2align 4
    .globl num_bit_or
    .type num_bit_or, @function
num_bit_or:
    .cfi_startproc
    endbr64
    movq 24(%rsp), %rax
    testq %rax, %rax
    jz .Lor_general
    cmpq 48(%rsp), %rax
    jne .Lor_general
    cmpb $0, 37(%rax)
    jne .Lor_general
    leaq 8(%rsp), %rsi
    leaq 32(%rsp), %rdx
    jmp *80(%rax)
.Lor_general:
    leaq 8(%rsp), %rsi
    leaq 32(%rsp), %rdx
    movl $1, %ecx
    jmp .Llogical_mixed
    .cfi_endproc
    .size num_bit_or, .-num_bit_or

    .p2align 4
    .globl num_bit_xor
    .type num_bit_xor, @function
num_bit_xor:
    .cfi_startproc
    endbr64
    movq 24(%rsp), %rax
    testq %rax, %rax
    jz .Lxor_general
    cmpq 48(%rsp), %rax
    jne .Lxor_general
    cmpb $0, 37(%rax)
    jne .Lxor_general
    leaq 8(%rsp), %rsi
    leaq 32(%rsp), %rdx
    jmp *88(%rax)
.Lxor_general:
    leaq 8(%rsp), %rsi
    leaq 32(%rsp), %rdx
    movl $2, %ecx
    jmp .Llogical_mixed
    .cfi_endproc
    .size num_bit_xor, .-num_bit_xor

    .p2align 4
    .globl number_complement
    .type number_complement, @function
number_complement:
    .cfi_startproc
    endbr64
    movq 24(%rsp), %rax
    testq %rax, %rax
    jz .Lnot_general
    jmp *96(%rax)
.Lnot_general:
    jmp num_complement_span
    .cfi_endproc
    .size number_complement, .-number_complement

    .p2align 4
    .hidden num_to_double_fallback
    .globl num_to_double
    .type num_to_double, @function
num_to_double:
    .cfi_startproc
    endbr64
    movq 24(%rsp), %rax
    testq %rax, %rax
    jz num_to_double_fallback
    movl 32(%rax), %eax
    subl $2, %eax
    cmpl $3, %eax
    ja num_to_double_fallback
    leaq .Lshort_binary64_table(%rip), %rdx
    movslq (%rdx,%rax,4), %rax
    addq %rdx, %rax
    jmp *%rax
.Lshort_binary64_u16:
    endbr64
    movzwl 8(%rsp), %eax
    pxor %xmm0, %xmm0
    cvtsi2sdl %eax, %xmm0
    ret
.Lshort_binary64_i16:
    endbr64
    movswl 8(%rsp), %eax
    pxor %xmm0, %xmm0
    cvtsi2sdl %eax, %xmm0
    ret
.Lshort_binary64_u32:
    endbr64
    movl 8(%rsp), %eax
    pxor %xmm0, %xmm0
    cvtsi2sdq %rax, %xmm0
    ret
.Lshort_binary64_i32:
    endbr64
    movl 8(%rsp), %eax
    pxor %xmm0, %xmm0
    cvtsi2sdl %eax, %xmm0
    ret
    .cfi_endproc
    .size num_to_double, .-num_to_double
    .pushsection .rodata
    .p2align 2
.Lshort_binary64_table:
    .long .Lshort_binary64_u16 - .Lshort_binary64_table
    .long .Lshort_binary64_i16 - .Lshort_binary64_table
    .long .Lshort_binary64_u32 - .Lshort_binary64_table
    .long .Lshort_binary64_i32 - .Lshort_binary64_table
    .popsection

    /* Checked primitive conversions share one direct type table and preserve the output on failure. */
    .p2align 4
    .hidden num_to_long_fallback
    .hidden num_to_ulong_fallback
    .globl num_to_long
    .type num_to_long, @function
num_to_long:
    .cfi_startproc
    endbr64
    movl $1, %r8d
    jmp .Lchecked_long_entry
    .cfi_endproc
    .size num_to_long, .-num_to_long

    .p2align 4
    .globl num_to_ulong
    .type num_to_ulong, @function
num_to_ulong:
    .cfi_startproc
    endbr64
    xorl %r8d, %r8d
.Lchecked_long_entry:
    testq %rdi, %rdi
    jz .Lchecked_long_reject
    movq 24(%rsp), %rax
    testq %rax, %rax
    jz .Lchecked_long_reject
    cmpb $0, 37(%rax)
    je .Lchecked_long_fallback
    movl 32(%rax), %ecx
    subl $2, %ecx
    cmpl $7, %ecx
    ja .Lchecked_long_fallback
    leaq .Lchecked_long_table(%rip), %rdx
    movslq (%rdx,%rcx,4), %rax
    addq %rdx, %rax
    jmp *%rax
.Lchecked_long_u16:
    endbr64
    movzwq 8(%rsp), %rax
    jmp .Lchecked_long_publish
.Lchecked_long_i16:
    endbr64
    movswq 8(%rsp), %rax
    jmp .Lchecked_long_signed
.Lchecked_long_u32:
    endbr64
    movl 8(%rsp), %eax
    jmp .Lchecked_long_publish
.Lchecked_long_i32:
    endbr64
    movslq 8(%rsp), %rax
    jmp .Lchecked_long_signed
.Lchecked_long_u64:
    endbr64
    movq 8(%rsp), %rax
.Lchecked_long_unsigned:
    testl %r8d, %r8d
    jz .Lchecked_long_publish
    testq %rax, %rax
    js .Lchecked_long_reject
    jmp .Lchecked_long_publish
.Lchecked_long_i64:
    endbr64
    movq 8(%rsp), %rax
.Lchecked_long_signed:
    testl %r8d, %r8d
    jnz .Lchecked_long_publish
    testq %rax, %rax
    js .Lchecked_long_reject
    jmp .Lchecked_long_publish
.Lchecked_long_u128:
    endbr64
    cmpq $0, 16(%rsp)
    jne .Lchecked_long_reject
    movq 8(%rsp), %rax
    jmp .Lchecked_long_unsigned
.Lchecked_long_i128:
    endbr64
    movq 8(%rsp), %rax
    xorl %edx, %edx
    testl %r8d, %r8d
    jz .Lchecked_long_extended
    movq %rax, %rdx
    sarq $63, %rdx
.Lchecked_long_extended:
    cmpq 16(%rsp), %rdx
    jne .Lchecked_long_reject
.Lchecked_long_publish:
    movq %rax, (%rdi)
    movl $1, %eax
    ret
.Lchecked_long_reject:
    xorl %eax, %eax
    ret
.Lchecked_long_fallback:
    testl %r8d, %r8d
    jnz num_to_long_fallback
    jmp num_to_ulong_fallback
    .cfi_endproc
    .size num_to_ulong, .-num_to_ulong
    .pushsection .rodata
    .p2align 2
.Lchecked_long_table:
    .long .Lchecked_long_u16 - .Lchecked_long_table
    .long .Lchecked_long_i16 - .Lchecked_long_table
    .long .Lchecked_long_u32 - .Lchecked_long_table
    .long .Lchecked_long_i32 - .Lchecked_long_table
    .long .Lchecked_long_u64 - .Lchecked_long_table
    .long .Lchecked_long_i64 - .Lchecked_long_table
    .long .Lchecked_long_u128 - .Lchecked_long_table
    .long .Lchecked_long_i128 - .Lchecked_long_table
    .popsection

    .p2align 4
    .hidden num_shl_fallback
    .globl num_shl
    .type num_shl, @function
num_shl:
    .cfi_startproc
    endbr64
    testq %rsi, %rsi
    js num_shl_fallback
    movq 24(%rsp), %rax
    testq %rax, %rax
    jz num_shl_fallback
    cmpl $9, 32(%rax)
    ja num_shl_fallback
    jmp *104(%rax)
    .cfi_endproc
    .size num_shl, .-num_shl

    .p2align 4
    .hidden num_shr_fallback
    .globl num_shr
    .type num_shr, @function
num_shr:
    .cfi_startproc
    endbr64
    movq 24(%rsp), %rax
    testq %rax, %rax
    jz num_shr_fallback
    cmpl $9, 32(%rax)
    ja num_shr_fallback
    testq %rsi, %rsi
    jle .Lpublic_shr_dispatch
    /* Unsigned primitive rows need no sign callback; signed and heap rows share their own query. */
    cmpw $1, 37(%rax)
    je .Lpublic_shr_dispatch
    subq $24, %rsp
    .cfi_adjust_cfa_offset 24
    movq %rdi, (%rsp)
    movq %rsi, 8(%rsp)
    leaq 32(%rsp), %rdi
    call *184(%rax)
    movq (%rsp), %rdi
    movq 8(%rsp), %rsi
    addq $24, %rsp
    .cfi_adjust_cfa_offset -24
    testl %eax, %eax
    js num_shr_fallback
    movq 24(%rsp), %rax
.Lpublic_shr_dispatch:
    jmp *112(%rax)
    .cfi_endproc
    .size num_shr, .-num_shr

    .p2align 4
    .globl number_shl_floor
    .type number_shl_floor, @function
number_shl_floor:
    .cfi_startproc
    endbr64
    movq 24(%rsp), %rax
    testq %rax, %rax
    jz .Lshl_general
    jmp *104(%rax)
.Lshl_general:
    xorl %edx, %edx
    testq %rsi, %rsi
    setns %dl
    jns .Lshl_span
    negq %rsi
.Lshl_span:
    jmp num_shift_span
    .cfi_endproc
    .size number_shl_floor, .-number_shl_floor

    .p2align 4
    .globl number_shr_floor
    .type number_shr_floor, @function
number_shr_floor:
    .cfi_startproc
    endbr64
    movq 24(%rsp), %rax
    testq %rax, %rax
    jz .Lshr_general
    jmp *112(%rax)
.Lshr_general:
    xorl %edx, %edx
    testq %rsi, %rsi
    sets %dl
    jns .Lshr_span
    negq %rsi
.Lshr_span:
    jmp num_shift_span
    .cfi_endproc
    .size number_shr_floor, .-number_shr_floor

    .p2align 4
    .globl num_set_bit
    .type num_set_bit, @function
num_set_bit:
    .cfi_startproc
    endbr64
    movl $1, %edx
    jmp numz_change_bit_owned
    .cfi_endproc
    .size num_set_bit, .-num_set_bit

    .p2align 4
    .globl num_clear_bit
    .type num_clear_bit, @function
num_clear_bit:
    .cfi_startproc
    endbr64
    xorl %edx, %edx
    jmp numz_change_bit_owned
    .cfi_endproc
    .size num_clear_bit, .-num_clear_bit

    .p2align 4
    .globl num_abs
    .type num_abs, @function
num_abs:
    .cfi_startproc
    endbr64
    movq 24(%rsp), %rax
    testq %rax, %rax
    jz .Labs_invalid
    movl $1, %esi
    jmp *128(%rax)
.Labs_invalid:
    pxor %xmm0, %xmm0
    movq %rdi, %rax
    movups %xmm0, (%rdi)
    movq $0, 16(%rdi)
    ret
    .cfi_endproc
    .size num_abs, .-num_abs

    .p2align 4
    .globl num_neg
    .type num_neg, @function
num_neg:
    .cfi_startproc
    endbr64
    movq 24(%rsp), %rax
    testq %rax, %rax
    jz .Lneg_invalid
    xorl %esi, %esi
    jmp *128(%rax)
.Lneg_invalid:
    pxor %xmm0, %xmm0
    movq %rdi, %rax
    movups %xmm0, (%rdi)
    movq $0, 16(%rdi)
    ret
    .cfi_endproc
    .size num_neg, .-num_neg

    .p2align 4
    .globl num_clone
    .type num_clone, @function
num_clone:
    .cfi_startproc
    endbr64
    movq 24(%rsp), %rax
    testq %rax, %rax
    jz .Lclone_invalid
    /* Non-primitive word one is the shared constant identity, never a reference count. */
    cmpq $0, 16(%rsp)
    je .Lclone_ordinary
    cmpb $0, 37(%rax)
    jne .Lclone_ordinary
    movdqu 8(%rsp), %xmm0
    movq %rax, 16(%rdi)
    movups %xmm0, (%rdi)
    movq %rdi, %rax
    ret
.Lclone_ordinary:
    jmp *160(%rax)
.Lclone_invalid:
    pxor %xmm0, %xmm0
    movq %rdi, %rax
    movups %xmm0, (%rdi)
    movq $0, 16(%rdi)
    ret
    .cfi_endproc
    .size num_clone, .-num_clone

/* Fixed-column reusable entries retain complete validation without an extra
 * operation-selector jump. SysV: RDI left, RSI right, RDX destination. */
    .p2align 4
    .globl num_add_into
    .type num_add_into, @function
num_add_into:
    .cfi_startproc
    endbr64
    /* A non-zero intersection proves all three addresses non-NULL. Otherwise C validates separately. */
    movq %rdi, %rax
    andq %rsi, %rax
    andq %rdx, %rax
    jz .Lreusable_add_mixed
    movq 16(%rdi), %rax
    testq %rax, %rax
    jz .Lreusable_invalid
    cmpq 16(%rsi), %rax
    jne .Lreusable_add_mixed
    movq 16(%rdx), %r8
    cmpq %r8, %rax
    jne .Lreusable_add_destination
    cmpb $0, 37(%rax)
    jne .Lreusable_native
    cmpl $1, 32(%rax)
    jne .Lreusable_add_mixed
    movq (%rdi), %rdi
    movq (%rsi), %rsi
    movq (%rdx), %rdx
.Lreusable_native:
    jmp *208(%rax)
.Lreusable_add_mixed:
    xorl %ecx, %ecx
    jmp num_primitive_binary
.Lreusable_add_destination:
    xorl %ecx, %ecx
.Lreusable_destination:
    testq %r8, %r8
    jz .Lreusable_invalid
    cmpb $0, 37(%rax)
    je num_primitive_binary
    cmpb $0, 37(%r8)
    je num_primitive_binary
    jmp *208(%rax,%rcx,8)
.Lreusable_invalid:
    xorl %eax, %eax
    ret
    .cfi_endproc
    .size num_add_into, .-num_add_into

/* Dispatch subtraction directly through its validated fixed column. */
    .p2align 4
    .globl num_sub_into
    .type num_sub_into, @function
num_sub_into:
    .cfi_startproc
    endbr64
    movq %rdi, %rax
    andq %rsi, %rax
    andq %rdx, %rax
    jz .Lreusable_subtract_mixed
    movq 16(%rdi), %rax
    testq %rax, %rax
    jz .Lreusable_invalid
    cmpq 16(%rsi), %rax
    jne .Lreusable_subtract_mixed
    movq 16(%rdx), %r8
    cmpq %r8, %rax
    jne .Lreusable_subtract_destination
    cmpb $0, 37(%rax)
    jne .Lreusable_subtract_native
    cmpl $1, 32(%rax)
    jne .Lreusable_subtract_mixed
    movq (%rdi), %rdi
    movq (%rsi), %rsi
    movq (%rdx), %rdx
.Lreusable_subtract_native:
    jmp *216(%rax)
.Lreusable_subtract_mixed:
    movl $1, %ecx
    jmp num_primitive_binary
.Lreusable_subtract_destination:
    movl $1, %ecx
    jmp .Lreusable_destination
    .cfi_endproc
    .size num_sub_into, .-num_sub_into

/* Select multiplication; the selected concrete method owns overflow and aliases. */
    .p2align 4
    .globl num_mul_into
    .type num_mul_into, @function
num_mul_into:
    .cfi_startproc
    endbr64
    movq %rdi, %rax
    andq %rsi, %rax
    andq %rdx, %rax
    jz .Lreusable_multiply_mixed
    movq 16(%rdi), %rax
    testq %rax, %rax
    jz .Lreusable_invalid
    cmpq 16(%rsi), %rax
    jne .Lreusable_multiply_mixed
    movq 16(%rdx), %r8
    cmpq %r8, %rax
    jne .Lreusable_multiply_destination
    cmpb $0, 37(%rax)
    jne .Lreusable_multiply_native
    cmpl $1, 32(%rax)
    jne .Lreusable_multiply_mixed
    movq (%rdi), %rdi
    movq (%rsi), %rsi
    movq (%rdx), %rdx
.Lreusable_multiply_native:
    jmp *224(%rax)
.Lreusable_multiply_mixed:
    movl $2, %ecx
    jmp num_primitive_binary
.Lreusable_multiply_destination:
    movl $2, %ecx
    jmp .Lreusable_destination
    .cfi_endproc
    .size num_mul_into, .-num_mul_into

/* Select the same reusable GCD column used by portable and mixed dispatch. */
    .p2align 4
    .globl num_gcd_into
    .type num_gcd_into, @function
num_gcd_into:
    .cfi_startproc
    endbr64
    movq %rdi, %rax
    andq %rsi, %rax
    andq %rdx, %rax
    jz .Lreusable_gcd_mixed
    movq 16(%rdi), %rax
    testq %rax, %rax
    jz .Lreusable_invalid
    cmpq 16(%rsi), %rax
    jne .Lreusable_gcd_mixed
    movq 16(%rdx), %r8
    cmpq %r8, %rax
    jne .Lreusable_gcd_destination
    cmpb $0, 37(%rax)
    jne .Lreusable_gcd_native
    cmpl $1, 32(%rax)
    jne .Lreusable_gcd_mixed
    movq (%rdi), %rdi
    movq (%rsi), %rsi
    movq (%rdx), %rdx
.Lreusable_gcd_native:
    jmp *232(%rax)
.Lreusable_gcd_mixed:
    movl $3, %ecx
    jmp num_primitive_binary
.Lreusable_gcd_destination:
    movl $3, %ecx
    jmp .Lreusable_destination
    .cfi_endproc
    .size num_gcd_into, .-num_gcd_into

    /* A known heap row and one of the eight primitive rows need neither common-type conversion nor copies. */
    .p2align 4
    .type .Llogical_mixed, @function
.Llogical_mixed:
    .cfi_startproc
    movq 16(%rsi), %rax
    movq 16(%rdx), %r8
    testq %rax, %rax
    jz num_primitive_bitwise
    testq %r8, %r8
    jz num_primitive_bitwise
    leaq number_numz_backend(%rip), %r9
    cmpq %r9, %rax
    je .Llogical_mixed_left_heap
    cmpq %r9, %r8
    jne num_primitive_bitwise
    movq %rax, %r10
    movq %rsi, %r9
    movq %rdx, %r8
    jmp .Llogical_mixed_row
.Llogical_mixed_left_heap:
    movq %r8, %r10
    movq %rdx, %r9
    movq %rsi, %r8
.Llogical_mixed_row:
    movl 32(%r10), %eax
    subl $2, %eax
    cmpl $7, %eax
    ja num_primitive_bitwise
    jmp numz_bitwise_mixed_handles
    .cfi_endproc
    .size .Llogical_mixed, .-.Llogical_mixed
.p2align 4
.globl num_divexact
.type num_divexact, @function
/* Reject inexact quotients, retaining the complete checked policy outside native unsigned word quotients. */
num_divexact:
    .cfi_startproc
    endbr64
    /* Unsigned primitive digits are already their complete canonical magnitude.
     * SysV leaves both borrowed handles intact on the stack for every fallback. */
    movq 24(%rsp), %rax
    movq 48(%rsp), %rcx
    testq %rax, %rax
    jz numz_divexact_checked_owned
    testq %rcx, %rcx
    jz numz_divexact_checked_owned
    cmpb $0, 37(%rax)
    je .Ldivexact_heap_pair
    cmpb $0, 38(%rax)
    jne numz_divexact_checked_owned
    cmpb $0, 37(%rcx)
    je .Ldivexact_primitive_heap
    cmpb $0, 38(%rcx)
    jne numz_divexact_checked_owned
    cmpq $0, 40(%rsp)
    jne numz_divexact_checked_owned
    movq 32(%rsp), %rcx
.Ldivexact_unsigned_word:
    testq %rcx, %rcx
    jz numz_divexact_checked_owned
    movq 16(%rsp), %rdx
    cmpq %rcx, %rdx
    jae numz_divexact_checked_owned
    movq 8(%rsp), %rax
    testb $1, %cl
    jnz .Ldivexact_odd_word
    divq %rcx
    testq %rdx, %rdx
    jnz numz_divexact_checked_owned
    movq %rax, %rsi
    jmp num_integer_from_u64
.Ldivexact_odd_word:
    /* The odd inverse yields a candidate modulo one word. Its complete product
     * must match both input words before an exact quotient can be published. */
    movq %rax, %r8
    movq %rdx, %r9
    movzbl %cl, %eax
    shrl $1, %eax
    leaq numz_odd_inverse_bytes(%rip), %r11
    movzbl (%r11,%rax), %eax
    leal (%rax,%rax), %r10d
    imull %eax, %eax
    imull %ecx, %eax
    subl %eax, %r10d
    leal (%r10,%r10), %eax
    imull %r10d, %r10d
    imull %ecx, %r10d
    subl %r10d, %eax
    leaq (%rax,%rax), %r10
    imulq %rax, %rax
    imulq %rcx, %rax
    subq %rax, %r10
    imulq %r8, %r10
    movq %r10, %rax
    mulq %rcx
    xorq %r8, %rax
    xorq %r9, %rdx
    orq %rdx, %rax
    jnz numz_divexact_checked_owned
    movq %r10, %rsi
    jmp num_integer_from_u64
.Ldivexact_primitive_heap:
    leaq number_numz_backend(%rip), %r8
    cmpq %r8, %rcx
    jne numz_divexact_checked_owned
    movq 32(%rsp), %r8
    cmpq $1, 16(%r8)
    jne numz_divexact_checked_owned
    testb $128, 31(%r8)
    jnz numz_divexact_checked_owned
    movq 8(%r8), %rcx
    movq (%rcx), %rcx
    jmp .Ldivexact_unsigned_word
.Ldivexact_heap_pair:
    leaq number_numz_backend(%rip), %r8
    cmpq %r8, %rax
    jne numz_divexact_checked_owned
    cmpb $0, 37(%rcx)
    je .Ldivexact_heap_views
    cmpb $0, 38(%rcx)
    jne numz_divexact_checked_owned
    cmpq $0, 40(%rsp)
    je numz_divexact_checked_owned
    testb $1, 32(%rsp)
    jz numz_divexact_checked_owned
    movq 8(%rsp), %r8
    cmpb $0, 31(%r8)
    js numz_divexact_checked_owned
    movq 16(%r8), %r9
    subq $3, %r9
    cmpq $1, %r9
    ja numz_divexact_checked_owned
    movq 8(%r8), %r8
    testq %r9, %r9
    jz .Ldivexact_pair_bound
    movq 40(%rsp), %rax
    cmpq %rax, 24(%r8)
    jae numz_divexact_checked_owned
.Ldivexact_pair_bound:
    /* Two low quotient digits are unique modulo B^2 for an odd divisor.
     * Their complete four-word product below still has to equal the input. */
    movq 32(%rsp), %r10
    movzbl %r10b, %eax
    shrl $1, %eax
    leaq numz_odd_inverse_bytes(%rip), %r11
    movzbl (%r11,%rax), %r11d
    movq %r10, %rax
    imulq %r11, %rax
    negq %rax
    addq $2, %rax
    imulq %rax, %r11
    movq %r10, %rax
    imulq %r11, %rax
    negq %rax
    addq $2, %rax
    imulq %rax, %r11
    movq %r10, %rax
    imulq %r11, %rax
    negq %rax
    addq $2, %rax
    imulq %rax, %r11
    movq (%r8), %r9
    imulq %r11, %r9
    movq %r9, %rax
    mulq %r10
    movq 8(%r8), %rsi
    subq %rdx, %rsi
    movq 40(%rsp), %rax
    imulq %r9, %rax
    subq %rax, %rsi
    imulq %r11, %rsi
    pushq %rbx
    .cfi_adjust_cfa_offset 8
    .cfi_offset %rbx, -16
    movq %rdi, %rbx
    subq $48, %rsp
    .cfi_adjust_cfa_offset 48
    movq %r9, 32(%rsp)
    movq %rsi, 40(%rsp)
    movq %rsp, %rdi
    leaq 32(%rsp), %rsi
    leaq 88(%rsp), %rdx
    call numz_words_mul_pair
    movq 64(%rsp), %r8
    movq 8(%r8), %r9
    movq (%rsp), %r10
    xorq (%r9), %r10
    movq 8(%rsp), %rax
    xorq 8(%r9), %rax
    orq %rax, %r10
    movq 16(%rsp), %rax
    xorq 16(%r9), %rax
    orq %rax, %r10
    movq 24(%rsp), %rax
    cmpq $4, 16(%r8)
    jne .Ldivexact_pair_verify
    xorq 24(%r9), %rax
.Ldivexact_pair_verify:
    orq %rax, %r10
    jnz .Ldivexact_pair_retry
    movq 32(%rsp), %rsi
    movq 40(%rsp), %rdx
    movq %rbx, %rdi
    .cfi_remember_state
    addq $48, %rsp
    .cfi_adjust_cfa_offset -48
    popq %rbx
    .cfi_adjust_cfa_offset -8
    .cfi_restore %rbx
    xorl %ecx, %ecx
    jmp num_integer_from_u128
    .cfi_restore_state
.Ldivexact_pair_retry:
    movq %rbx, %rdi
    addq $48, %rsp
    .cfi_adjust_cfa_offset -48
    popq %rbx
    .cfi_adjust_cfa_offset -8
    .cfi_restore %rbx
    jmp numz_divexact_checked_owned
.Ldivexact_heap_views:
    leaq number_numz_backend(%rip), %rax
    cmpq %rax, %rcx
    jne numz_divexact_checked_owned
    movq 8(%rsp), %r8
    movq 32(%rsp), %r9
    movq 16(%r8), %rax
    movq 16(%r9), %rcx
    cmpq $2, %rax
    jbe numz_divexact_checked_owned
    testq %rcx, %rcx
    jz numz_divexact_checked_owned
    cmpq %rcx, %rax
    jb numz_divexact_checked_owned
    movq %rax, %r10
    subq %rcx, %r10
    cmpq $3, %r10
    jae numz_divexact_heap_owned
    /* The concrete tags already proved both layouts. Lend only the read-only
     * declaration interface; the C kernel retains all scratch and exactness policy. */
    subq $88, %rsp
    .cfi_adjust_cfa_offset 88
    movq %rax, 8(%rsp)
    movq %rcx, 48(%rsp)
    movq 8(%r8), %rax
    movq %rax, (%rsp)
    movq 8(%r9), %rax
    movq %rax, 40(%rsp)
    movzbl 31(%r8), %eax
    shrb $7, %al
    movb %al, 16(%rsp)
    movzbl 31(%r9), %eax
    shrb $7, %al
    movb %al, 56(%rsp)
    movq %rsp, %rsi
    leaq 40(%rsp), %rdx
    movq 8(%rsp), %rax
    subq 48(%rsp), %rax
    cmpq $3, %rax
    jb .Ldivexact_short_view_quotient
    call numz_divexact_span_owned
    jmp .Ldivexact_view_complete
.Ldivexact_short_view_quotient:
    call numz_divexact_wide_views
.Ldivexact_view_complete:
    addq $88, %rsp
    .cfi_adjust_cfa_offset -88
    ret
    .cfi_endproc
.size num_divexact, .-num_divexact

/* Forward owning sequence results without an intermediate C structure-return frame. */
.p2align 4
.globl num_lucas
.type num_lucas, @function
num_lucas:
    .cfi_startproc
    endbr64
    jmp numz_lucas
    .cfi_endproc
.size num_lucas, .-num_lucas

/* Preserve the concrete Fibonacci implementation's exact ownership and failure policy. */
.p2align 4
.globl num_fibonacci
.type num_fibonacci, @function
num_fibonacci:
    .cfi_startproc
    endbr64
    jmp numz_fibonacci
    .cfi_endproc
.size num_fibonacci, .-num_fibonacci

/* Preserve the concrete factorial implementation's exact ownership and failure policy. */
.p2align 4
.globl num_factorial
.type num_factorial, @function
num_factorial:
    .cfi_startproc
    endbr64
    jmp numz_factorial_owned
    .cfi_endproc
.size num_factorial, .-num_factorial

.section .note.GNU-stack,"",@progbits
