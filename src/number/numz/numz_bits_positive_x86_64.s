/**
 * @file numz_bits_positive_x86_64.s
 * @brief Baseline vector logical kernels for borrowed non-negative magnitude spans.
 *
 * Each operation resolves its common span once. Wide spans use sixteen-word
 * packets, followed by the shared four/two/one-word tails. Disjunction and exclusive disjunction
 * share a single unequal-span tail copier with the established word kernel.
 * Conjunction and exclusive disjunction share final normalisation. Empty spans
 * need no readable words. All storage belongs to the caller; no allocation,
 * optional instruction set or retained input is introduced.
 * Proved four/eight-word results use fixed packets without a general tail selector.
 */
.text
.p2align 4
.globl numz_bitwise_positive_and_known
.hidden numz_bitwise_positive_and_known
.type numz_bitwise_positive_and_known, @function
numz_bitwise_positive_and_known:
    .cfi_startproc
    endbr64
    cmpq $4, %rdx
    je .Lpositive_and_known_four
    cmpq $8, %rdx
    jne .Lpositive_and_known_general
    movdqu 32(%rsi), %xmm0
    movdqu 32(%rcx), %xmm1
    movdqu 48(%rsi), %xmm2
    movdqu 48(%rcx), %xmm3
    pand %xmm1, %xmm0
    pand %xmm3, %xmm2
    movups %xmm0, 32(%rdi)
    movups %xmm2, 48(%rdi)
.Lpositive_and_known_four:
    movdqu (%rsi), %xmm0
    movdqu (%rcx), %xmm1
    movdqu 16(%rsi), %xmm2
    movdqu 16(%rcx), %xmm3
    pand %xmm1, %xmm0
    pand %xmm3, %xmm2
    movups %xmm0, (%rdi)
    movups %xmm2, 16(%rdi)
    movq %rdx, %rax
    ret
.Lpositive_and_known_general:
    movq %rdx, %r9
    xorl %r11d, %r11d
    jmp .Lpositive_and_span
    .cfi_endproc
.size numz_bitwise_positive_and_known, .-numz_bitwise_positive_and_known

.p2align 4
.globl numz_bitwise_positive_and
.hidden numz_bitwise_positive_and
.type numz_bitwise_positive_and, @function
numz_bitwise_positive_and:
    .cfi_startproc
    endbr64
    cmpq %r8, %rdx
    cmovaq %r8, %rdx
    movq %rdx, %r9
    movl $1, %r11d
.Lpositive_and_span:
    cmpq $32, %rdx
    jae .Lpositive_and_wide
    movq %rdx, %r8
    andq $-4, %r8
    xorl %eax, %eax
    testq %r8, %r8
    jz .Lpositive_and_tail
.Lpositive_and_packet:
    movdqu (%rsi,%rax,8), %xmm0
    movdqu (%rcx,%rax,8), %xmm1
    movdqu 16(%rsi,%rax,8), %xmm2
    movdqu 16(%rcx,%rax,8), %xmm3
    pand %xmm1, %xmm0
    pand %xmm3, %xmm2
    movups %xmm0, (%rdi,%rax,8)
    movups %xmm2, 16(%rdi,%rax,8)
    addq $4, %rax
    cmpq %r8, %rax
    jb .Lpositive_and_packet
    jmp .Lpositive_and_tail
.Lpositive_and_wide:
    movq %rdx, %r8
    andq $-16, %r8
    xorl %eax, %eax
.Lpositive_and_wide_packet:
    movdqu (%rsi,%rax,8), %xmm0
    movdqu (%rcx,%rax,8), %xmm1
    movdqu 16(%rsi,%rax,8), %xmm2
    movdqu 16(%rcx,%rax,8), %xmm3
    pand %xmm1, %xmm0
    pand %xmm3, %xmm2
    movups %xmm0, (%rdi,%rax,8)
    movups %xmm2, 16(%rdi,%rax,8)
    movdqu 32(%rsi,%rax,8), %xmm0
    movdqu 32(%rcx,%rax,8), %xmm1
    movdqu 48(%rsi,%rax,8), %xmm2
    movdqu 48(%rcx,%rax,8), %xmm3
    pand %xmm1, %xmm0
    pand %xmm3, %xmm2
    movups %xmm0, 32(%rdi,%rax,8)
    movups %xmm2, 48(%rdi,%rax,8)
    movdqu 64(%rsi,%rax,8), %xmm0
    movdqu 64(%rcx,%rax,8), %xmm1
    movdqu 80(%rsi,%rax,8), %xmm2
    movdqu 80(%rcx,%rax,8), %xmm3
    pand %xmm1, %xmm0
    pand %xmm3, %xmm2
    movups %xmm0, 64(%rdi,%rax,8)
    movups %xmm2, 80(%rdi,%rax,8)
    movdqu 96(%rsi,%rax,8), %xmm0
    movdqu 96(%rcx,%rax,8), %xmm1
    movdqu 112(%rsi,%rax,8), %xmm2
    movdqu 112(%rcx,%rax,8), %xmm3
    pand %xmm1, %xmm0
    pand %xmm3, %xmm2
    movups %xmm0, 96(%rdi,%rax,8)
    movups %xmm2, 112(%rdi,%rax,8)
    addq $16, %rax
    cmpq %r8, %rax
    jb .Lpositive_and_wide_packet
    movq %rdx, %r8
    andq $-4, %r8
    cmpq %r8, %rax
    jb .Lpositive_and_packet
.Lpositive_and_tail:
    testb $2, %dl
    jz .Lpositive_and_one
    movdqu (%rsi,%rax,8), %xmm0
    movdqu (%rcx,%rax,8), %xmm1
    pand %xmm1, %xmm0
    movups %xmm0, (%rdi,%rax,8)
    addq $2, %rax
.Lpositive_and_one:
    testb $1, %dl
    jz .Lpositive_trim_selected
    movq (%rsi,%rax,8), %r8
    andq (%rcx,%rax,8), %r8
    movq %r8, (%rdi,%rax,8)
    jmp .Lpositive_trim_selected
    .cfi_endproc
.size numz_bitwise_positive_and, .-numz_bitwise_positive_and

.p2align 4
.globl numz_bitwise_positive_or_known
.hidden numz_bitwise_positive_or_known
.type numz_bitwise_positive_or_known, @function
numz_bitwise_positive_or_known:
    .cfi_startproc
    endbr64
    cmpq $4, %rdx
    je .Lpositive_or_known_four
    cmpq $8, %rdx
    jne .Lpositive_or_known_general
    movdqu 32(%rsi), %xmm0
    movdqu 32(%rcx), %xmm1
    movdqu 48(%rsi), %xmm2
    movdqu 48(%rcx), %xmm3
    por %xmm1, %xmm0
    por %xmm3, %xmm2
    movups %xmm0, 32(%rdi)
    movups %xmm2, 48(%rdi)
.Lpositive_or_known_four:
    movdqu (%rsi), %xmm0
    movdqu (%rcx), %xmm1
    movdqu 16(%rsi), %xmm2
    movdqu 16(%rcx), %xmm3
    por %xmm1, %xmm0
    por %xmm3, %xmm2
    movups %xmm0, (%rdi)
    movups %xmm2, 16(%rdi)
    movq %rdx, %rax
    ret
.Lpositive_or_known_general:
    movq %rdx, %r9
    xorl %r11d, %r11d
    jmp .Lpositive_or_span
    .cfi_endproc
.size numz_bitwise_positive_or_known, .-numz_bitwise_positive_or_known

.p2align 4
.globl numz_bitwise_positive_or
.hidden numz_bitwise_positive_or
.type numz_bitwise_positive_or, @function
numz_bitwise_positive_or:
    .cfi_startproc
    endbr64
    movq %rdx, %r9
    movq %rsi, %r10
    cmpq %r8, %rdx
    cmovaq %r8, %rdx
    cmovbq %r8, %r9
    cmovbq %rcx, %r10
    xorl %r11d, %r11d
.Lpositive_or_span:
    cmpq $32, %rdx
    jae .Lpositive_or_wide
    movq %rdx, %r8
    andq $-4, %r8
    xorl %eax, %eax
    testq %r8, %r8
    jz .Lpositive_or_tail
.Lpositive_or_packet:
    movdqu (%rsi,%rax,8), %xmm0
    movdqu (%rcx,%rax,8), %xmm1
    movdqu 16(%rsi,%rax,8), %xmm2
    movdqu 16(%rcx,%rax,8), %xmm3
    por %xmm1, %xmm0
    por %xmm3, %xmm2
    movups %xmm0, (%rdi,%rax,8)
    movups %xmm2, 16(%rdi,%rax,8)
    addq $4, %rax
    cmpq %r8, %rax
    jb .Lpositive_or_packet
    jmp .Lpositive_or_tail
.Lpositive_or_wide:
    movq %rdx, %r8
    andq $-16, %r8
    xorl %eax, %eax
.Lpositive_or_wide_packet:
    movdqu (%rsi,%rax,8), %xmm0
    movdqu (%rcx,%rax,8), %xmm1
    movdqu 16(%rsi,%rax,8), %xmm2
    movdqu 16(%rcx,%rax,8), %xmm3
    por %xmm1, %xmm0
    por %xmm3, %xmm2
    movups %xmm0, (%rdi,%rax,8)
    movups %xmm2, 16(%rdi,%rax,8)
    movdqu 32(%rsi,%rax,8), %xmm0
    movdqu 32(%rcx,%rax,8), %xmm1
    movdqu 48(%rsi,%rax,8), %xmm2
    movdqu 48(%rcx,%rax,8), %xmm3
    por %xmm1, %xmm0
    por %xmm3, %xmm2
    movups %xmm0, 32(%rdi,%rax,8)
    movups %xmm2, 48(%rdi,%rax,8)
    movdqu 64(%rsi,%rax,8), %xmm0
    movdqu 64(%rcx,%rax,8), %xmm1
    movdqu 80(%rsi,%rax,8), %xmm2
    movdqu 80(%rcx,%rax,8), %xmm3
    por %xmm1, %xmm0
    por %xmm3, %xmm2
    movups %xmm0, 64(%rdi,%rax,8)
    movups %xmm2, 80(%rdi,%rax,8)
    movdqu 96(%rsi,%rax,8), %xmm0
    movdqu 96(%rcx,%rax,8), %xmm1
    movdqu 112(%rsi,%rax,8), %xmm2
    movdqu 112(%rcx,%rax,8), %xmm3
    por %xmm1, %xmm0
    por %xmm3, %xmm2
    movups %xmm0, 96(%rdi,%rax,8)
    movups %xmm2, 112(%rdi,%rax,8)
    addq $16, %rax
    cmpq %r8, %rax
    jb .Lpositive_or_wide_packet
    movq %rdx, %r8
    andq $-4, %r8
    cmpq %r8, %rax
    jb .Lpositive_or_packet
.Lpositive_or_tail:
    testb $2, %dl
    jz .Lpositive_or_one
    movdqu (%rsi,%rax,8), %xmm0
    movdqu (%rcx,%rax,8), %xmm1
    por %xmm1, %xmm0
    movups %xmm0, (%rdi,%rax,8)
    addq $2, %rax
.Lpositive_or_one:
    testb $1, %dl
    jz .Lpositive_finish
    movq (%rsi,%rax,8), %r8
    orq (%rcx,%rax,8), %r8
    movq %r8, (%rdi,%rax,8)
    jmp .Lpositive_finish
    .cfi_endproc
.size numz_bitwise_positive_or, .-numz_bitwise_positive_or

.p2align 4
.globl numz_bitwise_positive_xor_known
.hidden numz_bitwise_positive_xor_known
.type numz_bitwise_positive_xor_known, @function
numz_bitwise_positive_xor_known:
    .cfi_startproc
    endbr64
    cmpq $4, %rdx
    je .Lpositive_xor_known_four
    cmpq $8, %rdx
    jne .Lpositive_xor_known_general
    movdqu 32(%rsi), %xmm0
    movdqu 32(%rcx), %xmm1
    movdqu 48(%rsi), %xmm2
    movdqu 48(%rcx), %xmm3
    pxor %xmm1, %xmm0
    pxor %xmm3, %xmm2
    movups %xmm0, 32(%rdi)
    movups %xmm2, 48(%rdi)
.Lpositive_xor_known_four:
    movdqu (%rsi), %xmm0
    movdqu (%rcx), %xmm1
    movdqu 16(%rsi), %xmm2
    movdqu 16(%rcx), %xmm3
    pxor %xmm1, %xmm0
    pxor %xmm3, %xmm2
    movups %xmm0, (%rdi)
    movups %xmm2, 16(%rdi)
    movq %rdx, %rax
    ret
.Lpositive_xor_known_general:
    movq %rdx, %r9
    xorl %r11d, %r11d
    jmp .Lpositive_xor_span
    .cfi_endproc
.size numz_bitwise_positive_xor_known, .-numz_bitwise_positive_xor_known

.p2align 4
.globl numz_bitwise_positive_xor
.hidden numz_bitwise_positive_xor
.type numz_bitwise_positive_xor, @function
numz_bitwise_positive_xor:
    .cfi_startproc
    endbr64
    movq %rdx, %r9
    movq %rsi, %r10
    cmpq %r8, %rdx
    cmovaq %r8, %rdx
    cmovbq %r8, %r9
    cmovbq %rcx, %r10
    movl $1, %r11d
.Lpositive_xor_span:
    cmpq $32, %rdx
    jae .Lpositive_xor_wide
    movq %rdx, %r8
    andq $-4, %r8
    xorl %eax, %eax
    testq %r8, %r8
    jz .Lpositive_xor_tail
.Lpositive_xor_packet:
    movdqu (%rsi,%rax,8), %xmm0
    movdqu (%rcx,%rax,8), %xmm1
    movdqu 16(%rsi,%rax,8), %xmm2
    movdqu 16(%rcx,%rax,8), %xmm3
    pxor %xmm1, %xmm0
    pxor %xmm3, %xmm2
    movups %xmm0, (%rdi,%rax,8)
    movups %xmm2, 16(%rdi,%rax,8)
    addq $4, %rax
    cmpq %r8, %rax
    jb .Lpositive_xor_packet
    jmp .Lpositive_xor_tail
.Lpositive_xor_wide:
    movq %rdx, %r8
    andq $-16, %r8
    xorl %eax, %eax
.Lpositive_xor_wide_packet:
    movdqu (%rsi,%rax,8), %xmm0
    movdqu (%rcx,%rax,8), %xmm1
    movdqu 16(%rsi,%rax,8), %xmm2
    movdqu 16(%rcx,%rax,8), %xmm3
    pxor %xmm1, %xmm0
    pxor %xmm3, %xmm2
    movups %xmm0, (%rdi,%rax,8)
    movups %xmm2, 16(%rdi,%rax,8)
    movdqu 32(%rsi,%rax,8), %xmm0
    movdqu 32(%rcx,%rax,8), %xmm1
    movdqu 48(%rsi,%rax,8), %xmm2
    movdqu 48(%rcx,%rax,8), %xmm3
    pxor %xmm1, %xmm0
    pxor %xmm3, %xmm2
    movups %xmm0, 32(%rdi,%rax,8)
    movups %xmm2, 48(%rdi,%rax,8)
    movdqu 64(%rsi,%rax,8), %xmm0
    movdqu 64(%rcx,%rax,8), %xmm1
    movdqu 80(%rsi,%rax,8), %xmm2
    movdqu 80(%rcx,%rax,8), %xmm3
    pxor %xmm1, %xmm0
    pxor %xmm3, %xmm2
    movups %xmm0, 64(%rdi,%rax,8)
    movups %xmm2, 80(%rdi,%rax,8)
    movdqu 96(%rsi,%rax,8), %xmm0
    movdqu 96(%rcx,%rax,8), %xmm1
    movdqu 112(%rsi,%rax,8), %xmm2
    movdqu 112(%rcx,%rax,8), %xmm3
    pxor %xmm1, %xmm0
    pxor %xmm3, %xmm2
    movups %xmm0, 96(%rdi,%rax,8)
    movups %xmm2, 112(%rdi,%rax,8)
    addq $16, %rax
    cmpq %r8, %rax
    jb .Lpositive_xor_wide_packet
    movq %rdx, %r8
    andq $-4, %r8
    cmpq %r8, %rax
    jb .Lpositive_xor_packet
.Lpositive_xor_tail:
    testb $2, %dl
    jz .Lpositive_xor_one
    movdqu (%rsi,%rax,8), %xmm0
    movdqu (%rcx,%rax,8), %xmm1
    pxor %xmm1, %xmm0
    movups %xmm0, (%rdi,%rax,8)
    addq $2, %rax
.Lpositive_xor_one:
    testb $1, %dl
    jz .Lpositive_finish
    movq (%rsi,%rax,8), %r8
    xorq (%rcx,%rax,8), %r8
    movq %r8, (%rdi,%rax,8)
    jmp .Lpositive_finish
    .cfi_endproc
.size numz_bitwise_positive_xor, .-numz_bitwise_positive_xor

/* R9 is the full result length; RDX is the processed common span. */
.type .Lpositive_finish, @function
.Lpositive_finish:
    .cfi_startproc
    cmpq %rdx, %r9
    je .Lpositive_trim_selected
    pushq %r12
    .cfi_adjust_cfa_offset 8
    .cfi_offset %r12, -16
    pushq %r13
    .cfi_adjust_cfa_offset 8
    .cfi_offset %r13, -24
    pushq %r14
    .cfi_adjust_cfa_offset 8
    .cfi_offset %r14, -32
    movq %rdi, %r12
    movq %r9, %r13
    movq %r11, %r14
    leaq (%r10,%rdx,8), %rsi
    leaq (%rdi,%rdx,8), %rdi
    movq %r9, %rcx
    subq %rdx, %rcx
    movq %rcx, %rdx
    call numz_words_copy
    movq %r12, %rdi
    movq %r13, %r9
    movq %r14, %r11
    popq %r14
    .cfi_adjust_cfa_offset -8
    .cfi_restore %r14
    popq %r13
    .cfi_adjust_cfa_offset -8
    .cfi_restore %r13
    popq %r12
    .cfi_adjust_cfa_offset -8
    .cfi_restore %r12
.Lpositive_trim_selected:
    testq %r11, %r11
    jz .Lpositive_return
.Lpositive_normalise:
    testq %r9, %r9
    jz .Lpositive_return
.Lpositive_trim_loop:
    cmpq $0, -8(%rdi,%r9,8)
    jne .Lpositive_return
    decq %r9
    jnz .Lpositive_trim_loop
.Lpositive_return:
    movq %r9, %rax
    ret
    .cfi_endproc
.size .Lpositive_finish, .-.Lpositive_finish

.section .note.GNU-stack,"",@progbits
