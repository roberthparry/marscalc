/**
 * @file numz_gcd_matrix_x86_64.s
 * @brief Complete baseline x86-64 application of bounded Euclidean transformation rows.
 *
 * Four unsigned products and two signed carry chains produce each pair of words.
 * Coefficient orientation is selected once. Equal-width words have no per-word
 * bounds checks; a shorter operand's missing high words require only two products.
 * The complete function owns no storage, makes no calls and uses no optional ISA.
 * The private interface and coefficient/result bounds are in numz_gcd.h.
 */
.text
.p2align 4
.globl numz_gcd_apply_matrix
.type numz_gcd_apply_matrix, @function
numz_gcd_apply_matrix:
    .cfi_startproc
    endbr64
    pushq %rbx
    .cfi_adjust_cfa_offset 8
    .cfi_offset %rbx, -16
    pushq %rbp
    .cfi_adjust_cfa_offset 8
    .cfi_offset %rbp, -24
    pushq %r12
    .cfi_adjust_cfa_offset 8
    .cfi_offset %r12, -32
    pushq %r13
    .cfi_adjust_cfa_offset 8
    .cfi_offset %r13, -40
    pushq %r14
    .cfi_adjust_cfa_offset 8
    .cfi_offset %r14, -48
    pushq %r15
    .cfi_adjust_cfa_offset 8
    .cfi_offset %r15, -56
    subq $40, %rsp
    .cfi_adjust_cfa_offset 40
    movq %rdx, %r12
    movq %r8, %r13
    movq %r9, %r8
    subq %r9, %rcx
    movq %rcx, %r9
    movq 96(%rsp), %rax
    movq %rax, %rdx
    negq %rdx
    cmovsq %rax, %rdx
    movq %rdx, (%rsp)
    movq 104(%rsp), %rax
    movq %rax, %rdx
    negq %rdx
    cmovsq %rax, %rdx
    movq %rdx, 8(%rsp)
    movq 112(%rsp), %rax
    movq %rax, %rdx
    negq %rdx
    cmovsq %rax, %rdx
    movq %rdx, 16(%rsp)
    movq 120(%rsp), %rax
    movq %rax, %rdx
    negq %rdx
    cmovsq %rax, %rdx
    movq %rdx, 24(%rsp)
    movq $0, 32(%rsp)
    cmpq $0, 104(%rsp)
    jle .Lmatrix_ready
    xchgq %r12, %r13
    movq (%rsp), %rax
    movq 8(%rsp), %rdx
    movq %rax, 8(%rsp)
    movq %rdx, (%rsp)
    movq 16(%rsp), %rax
    movq 24(%rsp), %rdx
    movq %rax, 24(%rsp)
    movq %rdx, 16(%rsp)
    movq $1, 32(%rsp)
.Lmatrix_ready:
    xorl %r14d, %r14d
    xorl %r15d, %r15d
    testq %r8, %r8
    jz .Lmatrix_tail
.p2align 4
.Lmatrix_both:
    movq (%r12), %r10
    movq (%r13), %r11
    movq %r10, %rax
    mulq (%rsp)
    movq %rax, %rbx
    movq %rdx, %rbp
    movq %r11, %rax
    mulq 8(%rsp)
    subq %rax, %rbx
    sbbq %rdx, %rbp
    movq %r14, %rcx
    sarq $63, %rcx
    addq %r14, %rbx
    adcq %rcx, %rbp
    movq %rbx, (%rdi)
    movq %rbp, %r14
    movq %r11, %rax
    mulq 24(%rsp)
    movq %rax, %rbx
    movq %rdx, %rbp
    movq %r10, %rax
    mulq 16(%rsp)
    subq %rax, %rbx
    sbbq %rdx, %rbp
    movq %r15, %rcx
    sarq $63, %rcx
    addq %r15, %rbx
    adcq %rcx, %rbp
    movq %rbx, (%rsi)
    movq %rbp, %r15
    addq $8, %r12
    addq $8, %r13
    addq $8, %rdi
    addq $8, %rsi
    decq %r8
    jnz .Lmatrix_both
.Lmatrix_tail:
    testq %r9, %r9
    jz .Lmatrix_done
    cmpq $0, 32(%rsp)
    jne .Lmatrix_only_y
.p2align 4
.Lmatrix_only_x:
    movq (%r12), %r10
    movq %r10, %rax
    mulq (%rsp)
    movq %r14, %rcx
    sarq $63, %rcx
    addq %r14, %rax
    adcq %rcx, %rdx
    movq %rax, (%rdi)
    movq %rdx, %r14
    movq %r10, %rax
    mulq 16(%rsp)
    movq %r15, %rbx
    movq %r15, %rbp
    sarq $63, %rbp
    subq %rax, %rbx
    sbbq %rdx, %rbp
    movq %rbx, (%rsi)
    movq %rbp, %r15
    addq $8, %r12
    addq $8, %rdi
    addq $8, %rsi
    decq %r9
    jnz .Lmatrix_only_x
    jmp .Lmatrix_done
.p2align 4
.Lmatrix_only_y:
    movq (%r13), %r11
    movq %r11, %rax
    mulq 8(%rsp)
    movq %r14, %rbx
    movq %r14, %rbp
    sarq $63, %rbp
    subq %rax, %rbx
    sbbq %rdx, %rbp
    movq %rbx, (%rdi)
    movq %rbp, %r14
    movq %r11, %rax
    mulq 24(%rsp)
    movq %r15, %rcx
    sarq $63, %rcx
    addq %r15, %rax
    adcq %rcx, %rdx
    movq %rax, (%rsi)
    movq %rdx, %r15
    addq $8, %r13
    addq $8, %rdi
    addq $8, %rsi
    decq %r9
    jnz .Lmatrix_only_y
.Lmatrix_done:
    addq $40, %rsp
    .cfi_adjust_cfa_offset -40
    popq %r15
    .cfi_adjust_cfa_offset -8
    .cfi_restore %r15
    popq %r14
    .cfi_adjust_cfa_offset -8
    .cfi_restore %r14
    popq %r13
    .cfi_adjust_cfa_offset -8
    .cfi_restore %r13
    popq %r12
    .cfi_adjust_cfa_offset -8
    .cfi_restore %r12
    popq %rbp
    .cfi_adjust_cfa_offset -8
    .cfi_restore %rbp
    popq %rbx
    .cfi_adjust_cfa_offset -8
    .cfi_restore %rbx
    ret
    .cfi_endproc
.size numz_gcd_apply_matrix, .-numz_gcd_apply_matrix
.section .note.GNU-stack,"",@progbits
