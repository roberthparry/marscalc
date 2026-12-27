/**
 * @file numz_modular_pair_x86_64.s
 * @brief Complete baseline x86-64 two-word Montgomery product and reduction.
 *
 * A register-resident four-word product and two unrolled low-word cancellations
 * retain the fifth carry explicitly. One masked subtraction publishes a reduced
 * residue only after every aliased input has been consumed. No allocation,
 * division, residue-dependent branch, numerical callback or optional instruction extension is required.
 */
.text
.p2align 4
.globl numz_montgomery_pair
.type numz_montgomery_pair, @function
numz_montgomery_pair:
    .cfi_startproc
    pushq %rbx
    .cfi_def_cfa_offset 16
    .cfi_offset %rbx, -16
    pushq %rbp
    .cfi_def_cfa_offset 24
    .cfi_offset %rbp, -24
    pushq %r12
    .cfi_def_cfa_offset 32
    .cfi_offset %r12, -32
    pushq %r13
    .cfi_def_cfa_offset 40
    .cfi_offset %r13, -40
    pushq %r14
    .cfi_def_cfa_offset 48
    .cfi_offset %r14, -48
    pushq %r15
    .cfi_def_cfa_offset 56
    .cfi_offset %r15, -56
    movq (%rcx), %rbx
    movq 8(%rcx), %rbp
    movq (%rsi), %r14
    movq 8(%rsi), %r15
    movq (%rdx), %rsi
    movq 8(%rdx), %rcx
    movq %rcx, -8(%rsp)
    movq %r14, %rax
    mulq %rsi
    movq %rax, %r9
    movq %rdx, %r10
    movq %r15, %rax
    mulq %rcx
    movq %rax, %r11
    movq %rdx, %r12
    movq %r14, %rax
    mulq -8(%rsp)
    addq %rax, %r10
    adcq %rdx, %r11
    adcq $0, %r12
    movq %r15, %rax
    mulq %rsi
    addq %rax, %r10
    adcq %rdx, %r11
    adcq $0, %r12
    xorl %r13d, %r13d
    movq %r9, %rcx
    imulq %r8, %rcx
    movq %rcx, %rax
    mulq %rbx
    addq %r9, %rax
    adcq %rdx, %r10
    adcq $0, %r11
    adcq $0, %r12
    adcq $0, %r13
    movq %rcx, %rax
    mulq %rbp
    addq %rax, %r10
    adcq %rdx, %r11
    adcq $0, %r12
    adcq $0, %r13
    movq %r10, %rcx
    imulq %r8, %rcx
    movq %rcx, %rax
    mulq %rbx
    addq %r10, %rax
    adcq %rdx, %r11
    adcq $0, %r12
    adcq $0, %r13
    movq %rcx, %rax
    mulq %rbp
    addq %rax, %r11
    adcq %rdx, %r12
    adcq $0, %r13
    movq %r11, %r9
    movq %r12, %r10
    subq %rbx, %r9
    sbbq %rbp, %r10
    setnc %al
    orb %al, %r13b
    cmovneq %r9, %r11
    cmovneq %r10, %r12
    movq %r11, (%rdi)
    movq %r12, 8(%rdi)
    popq %r15
    .cfi_restore %r15
    .cfi_def_cfa_offset 48
    popq %r14
    .cfi_restore %r14
    .cfi_def_cfa_offset 40
    popq %r13
    .cfi_restore %r13
    .cfi_def_cfa_offset 32
    popq %r12
    .cfi_restore %r12
    .cfi_def_cfa_offset 24
    popq %rbp
    .cfi_restore %rbp
    .cfi_def_cfa_offset 16
    popq %rbx
    .cfi_restore %rbx
    .cfi_def_cfa_offset 8
    ret
    .cfi_endproc
.size numz_montgomery_pair, .-numz_montgomery_pair

.p2align 4
.globl numz_montgomery_pair_exit
.type numz_montgomery_pair_exit, @function
numz_montgomery_pair_exit:
    .cfi_startproc
    pushq %rbx
    .cfi_def_cfa_offset 16
    .cfi_offset %rbx, -16
    pushq %rbp
    .cfi_def_cfa_offset 24
    .cfi_offset %rbp, -24
    movq (%rdx), %r8
    movq 8(%rdx), %r9
    movq (%rsi), %r10
    movq 8(%rsi), %r11
    xorl %ebx, %ebx
    xorl %ebp, %ebp
    movq %r10, %rsi
    imulq %rcx, %rsi
    movq %rsi, %rax
    mulq %r8
    addq %r10, %rax
    adcq %rdx, %r11
    adcq $0, %rbx
    adcq $0, %rbp
    movq %rsi, %rax
    mulq %r9
    addq %rax, %r11
    adcq %rdx, %rbx
    adcq $0, %rbp
    movq %r11, %rsi
    imulq %rcx, %rsi
    movq %rsi, %rax
    mulq %r8
    addq %r11, %rax
    adcq %rdx, %rbx
    adcq $0, %rbp
    movq %rsi, %rax
    mulq %r9
    addq %rax, %rbx
    adcq %rdx, %rbp
    movq %rbx, (%rdi)
    movq %rbp, 8(%rdi)
    popq %rbp
    .cfi_restore %rbp
    .cfi_def_cfa_offset 16
    popq %rbx
    .cfi_restore %rbx
    .cfi_def_cfa_offset 8
    ret
    .cfi_endproc
.size numz_montgomery_pair_exit, .-numz_montgomery_pair_exit
.section .note.GNU-stack,"",@progbits
