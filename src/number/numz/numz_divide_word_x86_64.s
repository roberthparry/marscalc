/*
 * @file numz_divide_word_x86_64.s
 * @brief Complete baseline SysV preparation for exact two-digit word division.
 *
 * Consume an odd original digit with DIV before normalisation. Up to two further
 * bounded DIVs construct M=floor((B^3-1)/D), B=2^64; a near-B identity removes
 * the high-digit DIV when its remainder fits the proved bound. A four-word immutable
 * descriptor is lent to the common C even-span loop, which performs no division
 * or runtime-helper calls. No storage or descriptor escapes the call. Register
 * arguments and the descriptor remain live in a bounded, aligned stack frame.
 * numz_words.h owns the descriptor and function declarations. This
 * entire function is assembly; no source macros or optional ISA are used.
 */
.text
.p2align 4
.globl numz_divide_word_pairs
.type numz_divide_word_pairs, @function
numz_divide_word_pairs:
    .cfi_startproc
    endbr64
    movq %rdx, %r10
    testq %r8, %r8
    jz .Lword_plan_empty
    testb $1, %r8b
    jz .Lword_plan_prepare
    decq %r8
    movq (%rsi,%r8,8), %rax
    movq %r9, %rdx
    divq %rcx
    movq %rax, (%rdi,%r8,8)
    movq %rdx, %r9
    testq %r8, %r8
    jz .Lword_plan_empty
.Lword_plan_prepare:
    subq $56, %rsp
    .cfi_adjust_cfa_offset 56
    movq %r10, 32(%rsp)
    movq %r8, 40(%rsp)
    movq %r9, 48(%rsp)
    movq %rcx, %r8
    bsrq %r8, %rcx
    xorq $63, %rcx
    shlq %cl, %r8
    movq %r8, (%rsp)
    movq %rcx, 24(%rsp)
    /* The same exact near-B reciprocal identity as the per-digit backend.
     * Its first remainder is c^2-1, so only the low inverse digit needs DIV. */
    movq %r8, %rax
    negq %rax
    movq %rax, %rdx
    shrq $32, %rdx
    jnz .Lword_plan_inverse_divide
    movq %rax, 8(%rsp)
    imulq %rax, %rax
    leaq -1(%rax), %rdx
    jmp .Lword_plan_inverse_low
.Lword_plan_inverse_divide:
    movq %r8, %rdx
    notq %rdx
    movq $-1, %rax
    divq %r8
    movq %rax, 8(%rsp)
.Lword_plan_inverse_low:
    /* remainder=B-D-1 proves v*D=(B-1)*(B-D); the low inverse digit is v too. */
    movq %r8, %r11
    notq %r11
    cmpq %r11, %rdx
    jne .Lword_plan_divide_low
    movq 8(%rsp), %rax
    jmp .Lword_plan_store_low
.Lword_plan_divide_low:
    movq $-1, %rax
    divq %r8
.Lword_plan_store_low:
    movq %rax, 16(%rsp)
    movq 32(%rsp), %rdx
    movq 40(%rsp), %rcx
    movq 48(%rsp), %r8
    movq %rsp, %r9
    call numz_divide_prepared_pairs@PLT
    addq $56, %rsp
    .cfi_adjust_cfa_offset -56
    ret
.Lword_plan_empty:
    movq %r10, %rax
    movq %r9, %rdx
    testq %rax, %rax
    jz .Lword_plan_return
    cmpq $1, -8(%rdi,%rax,8)
    sbbq $0, %rax
.Lword_plan_return:
    ret
    .cfi_endproc
.size numz_divide_word_pairs, .-numz_divide_word_pairs
.section .note.GNU-stack,"",@progbits
