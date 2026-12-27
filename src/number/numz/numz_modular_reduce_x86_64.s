/**
 * @file numz_modular_reduce_x86_64.s
 * @brief Complete baseline x86-64 Montgomery cancellation with four-word row batches.
 *
 * The inner product keeps its carry in a register and processes four modulus
 * words per loop. Discarded low words retain each row's carry until one full-width
 * addition; no carry-dependent propagation loop is needed.
 * Four-word products instead remain in registers throughout all cancellation
 * rounds, including the ninth carry held in the first discarded register.
 * Final comparison, subtraction and publication belong to this allocation-free
 * function, using masked selection without residue-dependent branches. No optional
 * instruction set is required by the baseline. Loader-selected BMI2/ADX entry points
 * share the same frame, final carry addition and masked publication. At eight and nine words,
 * independent carry/overflow chains accumulate successive product lows and preceding
 * product highs without serialising two carry propagations after every multiplication.
 * Alternating high-product registers eliminate intervening carry moves. The cancelled
 * low word is overwritten by its row carry directly, without first storing its known zero.
 * Eight-word rows retain the next low word in a register and prepare its coefficient
 * before the current carry chains finish; MULX preserves both live flags. The next row
 * therefore avoids loading a just-written word before starting its coefficient product.
 * Ordinary eight-word powers share the same cancellation rows, then retain a residue below the
 * radix without comparing it with the modulus. Only a carry beyond the radix requires subtraction.
 * This separate variable-time entry is never selected by the fixed-schedule secure-power path.
 */
.text
.p2align 4
.globl numz_montgomery_reduce_baseline
.hidden numz_montgomery_reduce_baseline
.type numz_montgomery_reduce_baseline, @function
numz_montgomery_reduce_baseline:
    .cfi_startproc
    endbr64
    leaq .Lmont_reduce_eight_row(%rip), %r11
    cmpq $9, %rcx
    jne .Lmont_reduce_common
    leaq .Lmont_reduce_row(%rip), %r11
.Lmont_reduce_common:
    cmpq $4, %rcx
    je .Lmont_reduce_four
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
    movq %rcx, %rbx
    leaq (,%rcx,8), %r12
    movq %rdx, %r13
    movq %rsi, %r14
    movq %rsi, %r15
    leaq -8(%rcx), %rax
    cmpq $1, %rax
    ja .Lmont_reduce_row
    jmp *%r11
.Lmont_reduce_row:
    movq (%r15), %r9
    imulq %r8, %r9
    xorl %ebp, %ebp
    xorl %r10d, %r10d
    movq %r12, %rcx
    shrq $5, %rcx
    je .Lmont_reduce_tail_test
.p2align 4
.Lmont_reduce_quad:
    movq (%r13,%r10), %rax
    mulq %r9
    addq %rbp, %rax
    adcq $0, %rdx
    addq (%r15,%r10), %rax
    adcq $0, %rdx
    movq %rax, (%r15,%r10)
    movq %rdx, %rbp
    movq 8(%r13,%r10), %rax
    mulq %r9
    addq %rbp, %rax
    adcq $0, %rdx
    addq 8(%r15,%r10), %rax
    adcq $0, %rdx
    movq %rax, 8(%r15,%r10)
    movq %rdx, %rbp
    movq 16(%r13,%r10), %rax
    mulq %r9
    addq %rbp, %rax
    adcq $0, %rdx
    addq 16(%r15,%r10), %rax
    adcq $0, %rdx
    movq %rax, 16(%r15,%r10)
    movq %rdx, %rbp
    movq 24(%r13,%r10), %rax
    mulq %r9
    addq %rbp, %rax
    adcq $0, %rdx
    addq 24(%r15,%r10), %rax
    adcq $0, %rdx
    movq %rax, 24(%r15,%r10)
    movq %rdx, %rbp
    addq $32, %r10
    decq %rcx
    jne .Lmont_reduce_quad
.Lmont_reduce_tail_test:
    cmpq %r12, %r10
    jae .Lmont_reduce_carry
.Lmont_reduce_tail:
    movq (%r13,%r10), %rax
    mulq %r9
    addq %rbp, %rax
    adcq $0, %rdx
    addq (%r15,%r10), %rax
    adcq $0, %rdx
    movq %rax, (%r15,%r10)
    movq %rdx, %rbp
    addq $8, %r10
    cmpq %r12, %r10
    jb .Lmont_reduce_tail
.Lmont_reduce_carry:
    movq %rbp, (%r15)
    addq $8, %r15
    decq %rbx
    jne .Lmont_reduce_row
.Lmont_reduce_add_setup:
    endbr64
    movq %r12, %rcx
    shrq $3, %rcx
    xorl %r10d, %r10d
    xorl %r9d, %r9d
    clc
.Lmont_reduce_add_carries:
    movq (%r15,%r10), %rax
    adcq (%r14,%r10), %rax
    movq %rax, (%rdi,%r10)
    leaq 8(%r10), %r10
    decq %rcx
    jne .Lmont_reduce_add_carries
    setc %r9b
    movq %r12, %rcx
    shrq $3, %rcx
    xorl %r10d, %r10d
    xorl %r11d, %r11d
    clc
.Lmont_reduce_subtract_word:
    movq (%rdi,%r10), %rax
    sbbq (%r13,%r10), %rax
    movq %rax, (%r14,%r10)
    leaq 8(%r10), %r10
    decq %rcx
    jne .Lmont_reduce_subtract_word
    setnc %r11b
    orb %r11b, %r9b
    negq %r9
    xorl %r10d, %r10d
    movq %r12, %rcx
    shrq $3, %rcx
.Lmont_reduce_select:
    movq (%r14,%r10), %rax
    movq (%rdi,%r10), %rdx
    xorq %rdx, %rax
    andq %r9, %rax
    xorq %rdx, %rax
    movq %rax, (%rdi,%r10)
    addq $8, %r10
    decq %rcx
    jne .Lmont_reduce_select
.Lmont_reduce_done:
    .cfi_remember_state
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
    .cfi_restore_state
.Lmont_reduce_eight_row:
    endbr64
    movq (%r15), %r9
    imulq %r8, %r9
    movq 0(%r13), %rax
    mulq %r9
    addq 0(%r15), %rax
    adcq $0, %rdx
    movq %rax, 0(%r15)
    movq %rdx, %rbp
    movq 8(%r13), %rax
    mulq %r9
    addq %rbp, %rax
    adcq $0, %rdx
    addq 8(%r15), %rax
    adcq $0, %rdx
    movq %rax, 8(%r15)
    movq %rdx, %rbp
    movq 16(%r13), %rax
    mulq %r9
    addq %rbp, %rax
    adcq $0, %rdx
    addq 16(%r15), %rax
    adcq $0, %rdx
    movq %rax, 16(%r15)
    movq %rdx, %rbp
    movq 24(%r13), %rax
    mulq %r9
    addq %rbp, %rax
    adcq $0, %rdx
    addq 24(%r15), %rax
    adcq $0, %rdx
    movq %rax, 24(%r15)
    movq %rdx, %rbp
    movq 32(%r13), %rax
    mulq %r9
    addq %rbp, %rax
    adcq $0, %rdx
    addq 32(%r15), %rax
    adcq $0, %rdx
    movq %rax, 32(%r15)
    movq %rdx, %rbp
    movq 40(%r13), %rax
    mulq %r9
    addq %rbp, %rax
    adcq $0, %rdx
    addq 40(%r15), %rax
    adcq $0, %rdx
    movq %rax, 40(%r15)
    movq %rdx, %rbp
    movq 48(%r13), %rax
    mulq %r9
    addq %rbp, %rax
    adcq $0, %rdx
    addq 48(%r15), %rax
    adcq $0, %rdx
    movq %rax, 48(%r15)
    movq %rdx, %rbp
    movq 56(%r13), %rax
    mulq %r9
    addq %rbp, %rax
    adcq $0, %rdx
    addq 56(%r15), %rax
    adcq $0, %rdx
    movq %rdx, (%r15)
    movq %rax, 56(%r15)
    addq $8, %r15
    decq %rbx
    jnz .Lmont_reduce_eight_row
    jmp .Lmont_reduce_add_setup
.p2align 4
.Lmont_reduce_eight_adx_setup:
    endbr64
    leaq .Lmont_reduce_add_setup(%rip), %rbp
    jmp .Lmont_reduce_eight_adx
.Lmont_reduce_eight_relaxed_setup:
    endbr64
    leaq .Lmont_reduce_eight_relaxed_finish(%rip), %rbp
.Lmont_reduce_eight_adx:
    endbr64
    movq (%r15), %rdx
    imulq %r8, %rdx
.Lmont_reduce_eight_prepared:
    xorl %ecx, %ecx
    mulxq 0(%r13), %r9, %rax
    movq 0(%r15), %r10
    adcxq %r9, %r10
    mulxq 8(%r13), %r9, %r10
    adoxq %r9, %rax
    adcxq 8(%r15), %rax
    movq %rax, 8(%r15)
    movq %rax, %rsi
    mulxq 16(%r13), %r9, %rax
    adoxq %r9, %r10
    adcxq 16(%r15), %r10
    movq %r10, 16(%r15)
    mulxq 24(%r13), %r9, %r10
    adoxq %r9, %rax
    adcxq 24(%r15), %rax
    movq %rax, 24(%r15)
    mulxq 32(%r13), %r9, %rax
    adoxq %r9, %r10
    adcxq 32(%r15), %r10
    movq %r10, 32(%r15)
    mulxq 40(%r13), %r9, %r10
    adoxq %r9, %rax
    adcxq 40(%r15), %rax
    movq %rax, 40(%r15)
    mulxq 48(%r13), %r9, %rax
    adoxq %r9, %r10
    adcxq 48(%r15), %r10
    movq %r10, 48(%r15)
    mulxq 56(%r13), %r9, %r10
    movq %rsi, %rdx
    mulxq %r8, %rdx, %r11
    adoxq %r9, %rax
    adcxq 56(%r15), %rax
    movq %rax, 56(%r15)
    adoxq %rcx, %r10
    adcxq %rcx, %r10
    movq %r10, (%r15)
    leaq 8(%r15), %r15
    decq %rbx
    jnz .Lmont_reduce_eight_prepared
    jmp *%rbp
.p2align 4
.Lmont_reduce_eight_relaxed_finish:
    endbr64
    /* For P<R^2, cancellation gives S<R+M. Removing M only when S>=R leaves a residue below R. */
    movq 0(%r15), %rax
    addq 0(%r14), %rax
    movq %rax, 0(%rdi)
    movq 8(%r15), %rax
    adcq 8(%r14), %rax
    movq %rax, 8(%rdi)
    movq 16(%r15), %rax
    adcq 16(%r14), %rax
    movq %rax, 16(%rdi)
    movq 24(%r15), %rax
    adcq 24(%r14), %rax
    movq %rax, 24(%rdi)
    movq 32(%r15), %rax
    adcq 32(%r14), %rax
    movq %rax, 32(%rdi)
    movq 40(%r15), %rax
    adcq 40(%r14), %rax
    movq %rax, 40(%rdi)
    movq 48(%r15), %rax
    adcq 48(%r14), %rax
    movq %rax, 48(%rdi)
    movq 56(%r15), %rax
    adcq 56(%r14), %rax
    movq %rax, 56(%rdi)
    jnc .Lmont_reduce_done
    movq 0(%rdi), %rax
    subq 0(%r13), %rax
    movq %rax, 0(%rdi)
    movq 8(%rdi), %rax
    sbbq 8(%r13), %rax
    movq %rax, 8(%rdi)
    movq 16(%rdi), %rax
    sbbq 16(%r13), %rax
    movq %rax, 16(%rdi)
    movq 24(%rdi), %rax
    sbbq 24(%r13), %rax
    movq %rax, 24(%rdi)
    movq 32(%rdi), %rax
    sbbq 32(%r13), %rax
    movq %rax, 32(%rdi)
    movq 40(%rdi), %rax
    sbbq 40(%r13), %rax
    movq %rax, 40(%rdi)
    movq 48(%rdi), %rax
    sbbq 48(%r13), %rax
    movq %rax, 48(%rdi)
    movq 56(%rdi), %rax
    sbbq 56(%r13), %rax
    movq %rax, 56(%rdi)
    jmp .Lmont_reduce_done
.p2align 4
.Lmont_reduce_nine_adx:
    endbr64
    movq (%r15), %rax
    imulq %r8, %rax
    movq %rax, %rdx
    xorl %ecx, %ecx
    mulxq 0(%r13), %r9, %rax
    movq 0(%r15), %r10
    adcxq %r9, %r10
    mulxq 8(%r13), %r9, %r10
    adoxq %r9, %rax
    adcxq 8(%r15), %rax
    movq %rax, 8(%r15)
    mulxq 16(%r13), %r9, %rax
    adoxq %r9, %r10
    adcxq 16(%r15), %r10
    movq %r10, 16(%r15)
    mulxq 24(%r13), %r9, %r10
    adoxq %r9, %rax
    adcxq 24(%r15), %rax
    movq %rax, 24(%r15)
    mulxq 32(%r13), %r9, %rax
    adoxq %r9, %r10
    adcxq 32(%r15), %r10
    movq %r10, 32(%r15)
    mulxq 40(%r13), %r9, %r10
    adoxq %r9, %rax
    adcxq 40(%r15), %rax
    movq %rax, 40(%r15)
    mulxq 48(%r13), %r9, %rax
    adoxq %r9, %r10
    adcxq 48(%r15), %r10
    movq %r10, 48(%r15)
    mulxq 56(%r13), %r9, %r10
    adoxq %r9, %rax
    adcxq 56(%r15), %rax
    movq %rax, 56(%r15)
    mulxq 64(%r13), %r9, %rax
    adoxq %r9, %r10
    adcxq 64(%r15), %r10
    movq %r10, 64(%r15)
    adoxq %rcx, %rax
    adcxq %rcx, %rax
    movq %rax, (%r15)
    leaq 8(%r15), %r15
    decq %rbx
    jnz .Lmont_reduce_nine_adx
    jmp .Lmont_reduce_add_setup
    .cfi_def_cfa_offset 8
    .cfi_restore %r15
    .cfi_restore %r14
    .cfi_restore %r13
    .cfi_restore %r12
    .cfi_restore %rbp
    .cfi_restore %rbx
.Lmont_reduce_four:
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
    movq %r8, %rbx
    movq %rdx, %rbp
    movq 0(%rsi), %r8
    movq 8(%rsi), %r9
    movq 16(%rsi), %r10
    movq 24(%rsi), %r11
    movq 32(%rsi), %r12
    movq 40(%rsi), %r13
    movq 48(%rsi), %r14
    movq 56(%rsi), %r15
    /* Cancel word 0; the discarded first register retains the final ninth carry. */
    movq %r8, %rsi
    imulq %rbx, %rsi
    movq 0(%rbp), %rax
    mulq %rsi
    addq %r8, %rax
    adcq $0, %rdx
    movq %rdx, %rcx
    xorl %r8d, %r8d
    movq 8(%rbp), %rax
    mulq %rsi
    addq %rcx, %rax
    adcq $0, %rdx
    addq %r9, %rax
    adcq $0, %rdx
    movq %rax, %r9
    movq %rdx, %rcx
    movq 16(%rbp), %rax
    mulq %rsi
    addq %rcx, %rax
    adcq $0, %rdx
    addq %r10, %rax
    adcq $0, %rdx
    movq %rax, %r10
    movq %rdx, %rcx
    movq 24(%rbp), %rax
    mulq %rsi
    addq %rcx, %rax
    adcq $0, %rdx
    addq %r11, %rax
    adcq $0, %rdx
    movq %rax, %r11
    movq %rdx, %rcx
    addq %rcx, %r12
    adcq $0, %r13
    adcq $0, %r14
    adcq $0, %r15
    adcq $0, %r8
    /* Cancel word 1; the discarded first register retains the final ninth carry. */
    movq %r9, %rsi
    imulq %rbx, %rsi
    movq 0(%rbp), %rax
    mulq %rsi
    addq %r9, %rax
    adcq $0, %rdx
    movq %rdx, %rcx
    movq 8(%rbp), %rax
    mulq %rsi
    addq %rcx, %rax
    adcq $0, %rdx
    addq %r10, %rax
    adcq $0, %rdx
    movq %rax, %r10
    movq %rdx, %rcx
    movq 16(%rbp), %rax
    mulq %rsi
    addq %rcx, %rax
    adcq $0, %rdx
    addq %r11, %rax
    adcq $0, %rdx
    movq %rax, %r11
    movq %rdx, %rcx
    movq 24(%rbp), %rax
    mulq %rsi
    addq %rcx, %rax
    adcq $0, %rdx
    addq %r12, %rax
    adcq $0, %rdx
    movq %rax, %r12
    movq %rdx, %rcx
    addq %rcx, %r13
    adcq $0, %r14
    adcq $0, %r15
    adcq $0, %r8
    /* Cancel word 2; the discarded first register retains the final ninth carry. */
    movq %r10, %rsi
    imulq %rbx, %rsi
    movq 0(%rbp), %rax
    mulq %rsi
    addq %r10, %rax
    adcq $0, %rdx
    movq %rdx, %rcx
    movq 8(%rbp), %rax
    mulq %rsi
    addq %rcx, %rax
    adcq $0, %rdx
    addq %r11, %rax
    adcq $0, %rdx
    movq %rax, %r11
    movq %rdx, %rcx
    movq 16(%rbp), %rax
    mulq %rsi
    addq %rcx, %rax
    adcq $0, %rdx
    addq %r12, %rax
    adcq $0, %rdx
    movq %rax, %r12
    movq %rdx, %rcx
    movq 24(%rbp), %rax
    mulq %rsi
    addq %rcx, %rax
    adcq $0, %rdx
    addq %r13, %rax
    adcq $0, %rdx
    movq %rax, %r13
    movq %rdx, %rcx
    addq %rcx, %r14
    adcq $0, %r15
    adcq $0, %r8
    /* Cancel word 3; the discarded first register retains the final ninth carry. */
    movq %r11, %rsi
    imulq %rbx, %rsi
    movq 0(%rbp), %rax
    mulq %rsi
    addq %r11, %rax
    adcq $0, %rdx
    movq %rdx, %rcx
    movq 8(%rbp), %rax
    mulq %rsi
    addq %rcx, %rax
    adcq $0, %rdx
    addq %r12, %rax
    adcq $0, %rdx
    movq %rax, %r12
    movq %rdx, %rcx
    movq 16(%rbp), %rax
    mulq %rsi
    addq %rcx, %rax
    adcq $0, %rdx
    addq %r13, %rax
    adcq $0, %rdx
    movq %rax, %r13
    movq %rdx, %rcx
    movq 24(%rbp), %rax
    mulq %rsi
    addq %rcx, %rax
    adcq $0, %rdx
    addq %r14, %rax
    adcq $0, %rdx
    movq %rax, %r14
    movq %rdx, %rcx
    addq %rcx, %r15
    adcq $0, %r8
    movq %r12, %rax
    movq %r13, %rdx
    movq %r14, %rsi
    movq %r15, %rcx
    subq 0(%rbp), %rax
    sbbq 8(%rbp), %rdx
    sbbq 16(%rbp), %rsi
    sbbq 24(%rbp), %rcx
    setnc %r9b
    testq %r8, %r8
    setne %r10b
    orb %r9b, %r10b
    cmovneq %rax, %r12
    cmovneq %rdx, %r13
    cmovneq %rsi, %r14
    cmovneq %rcx, %r15
    movq %r12, 0(%rdi)
    movq %r13, 8(%rdi)
    movq %r14, 16(%rdi)
    movq %r15, 24(%rdi)
.Lmont_four_done:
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
.size numz_montgomery_reduce_baseline, .-numz_montgomery_reduce_baseline

.p2align 4
.globl numz_montgomery_reduce_adx
.hidden numz_montgomery_reduce_adx
.type numz_montgomery_reduce_adx, @function
numz_montgomery_reduce_adx:
    .cfi_startproc
    endbr64
    leaq .Lmont_reduce_eight_adx_setup(%rip), %r11
    cmpq $9, %rcx
    jne .Lmont_reduce_common
    leaq .Lmont_reduce_nine_adx(%rip), %r11
    jmp .Lmont_reduce_common
    .cfi_endproc
.size numz_montgomery_reduce_adx, .-numz_montgomery_reduce_adx

.p2align 4
.globl numz_montgomery_reduce_relaxed_adx
.hidden numz_montgomery_reduce_relaxed_adx
.type numz_montgomery_reduce_relaxed_adx, @function
numz_montgomery_reduce_relaxed_adx:
    .cfi_startproc
    endbr64
    cmpq $8, %rcx
    jne numz_montgomery_reduce_adx
    leaq .Lmont_reduce_eight_relaxed_setup(%rip), %r11
    jmp .Lmont_reduce_common
    .cfi_endproc
.size numz_montgomery_reduce_relaxed_adx, .-numz_montgomery_reduce_relaxed_adx

/* Fixed row widths retain their whole accumulated selection in caller-saved registers. */
.p2align 4
.globl numz_montgomery_select
.type numz_montgomery_select, @function
numz_montgomery_select:
    .cfi_startproc
    cmpq $4, %rdx
    je .Lselect_four
    cmpq $8, %rdx
    je .Lselect_eight
    cmpq $1, %rdx
    je .Lselect_one
    cmpq $2, %rdx
    je .Lselect_pair
    xorl %r9d, %r9d
.Lselect_clear:
    movq $0, (%rdi,%r9,8)
    incq %r9
    cmpq %rdx, %r9
    jb .Lselect_clear
    xorl %r11d, %r11d
.Lselect_general_entry:
    xorl %eax, %eax
    cmpl %r8d, %r11d
    sete %al
    negq %rax
    xorl %r9d, %r9d
.Lselect_general_word:
    movq (%rsi,%r9,8), %r10
    andq %rax, %r10
    orq %r10, (%rdi,%r9,8)
    incq %r9
    cmpq %rdx, %r9
    jb .Lselect_general_word
    leaq (%rsi,%rdx,8), %rsi
    incq %r11
    cmpl %ecx, %r11d
    jb .Lselect_general_entry
    ret
.Lselect_one:
    xorl %r9d, %r9d
    xorl %r11d, %r11d
.Lselect_one_entry:
    xorl %eax, %eax
    cmpl %r8d, %r11d
    sete %al
    negq %rax
    movq (%rsi), %rdx
    andq %rax, %rdx
    orq %rdx, %r9
    addq $8, %rsi
    incl %r11d
    cmpl %ecx, %r11d
    jb .Lselect_one_entry
    movq %r9, (%rdi)
    ret
.Lselect_pair:
    xorl %r9d, %r9d
    xorl %r10d, %r10d
    xorl %r11d, %r11d
.Lselect_pair_entry:
    xorl %eax, %eax
    cmpl %r8d, %r11d
    sete %al
    negq %rax
    movq (%rsi), %rdx
    andq %rax, %rdx
    orq %rdx, %r9
    movq 8(%rsi), %rdx
    andq %rax, %rdx
    orq %rdx, %r10
    addq $16, %rsi
    incl %r11d
    cmpl %ecx, %r11d
    jb .Lselect_pair_entry
    movq %r9, (%rdi)
    movq %r10, 8(%rdi)
    ret
.Lselect_four:
    pxor %xmm0, %xmm0
    pxor %xmm1, %xmm1
    pxor %xmm11, %xmm11
    pcmpeqd %xmm12, %xmm12
    psrld $31, %xmm12
    movd %r8d, %xmm10
    pshufd $0, %xmm10, %xmm10
.Lselect_four_entry:
    movdqa %xmm11, %xmm4
    pcmpeqd %xmm10, %xmm4
    paddd %xmm12, %xmm11
    movdqu (%rsi), %xmm5
    movdqu 16(%rsi), %xmm6
    pand %xmm4, %xmm5
    pand %xmm4, %xmm6
    por %xmm5, %xmm0
    por %xmm6, %xmm1
    addq $32, %rsi
    decl %ecx
    jnz .Lselect_four_entry
    movdqu %xmm0, (%rdi)
    movdqu %xmm1, 16(%rdi)
    ret
.Lselect_eight:
    pxor %xmm0, %xmm0
    pxor %xmm1, %xmm1
    pxor %xmm2, %xmm2
    pxor %xmm3, %xmm3
    pxor %xmm11, %xmm11
    pcmpeqd %xmm12, %xmm12
    psrld $31, %xmm12
    movd %r8d, %xmm10
    pshufd $0, %xmm10, %xmm10
.Lselect_eight_entry:
    movdqa %xmm11, %xmm4
    pcmpeqd %xmm10, %xmm4
    paddd %xmm12, %xmm11
    movdqu (%rsi), %xmm5
    movdqu 16(%rsi), %xmm6
    movdqu 32(%rsi), %xmm7
    movdqu 48(%rsi), %xmm8
    pand %xmm4, %xmm5
    pand %xmm4, %xmm6
    pand %xmm4, %xmm7
    pand %xmm4, %xmm8
    por %xmm5, %xmm0
    por %xmm6, %xmm1
    por %xmm7, %xmm2
    por %xmm8, %xmm3
    addq $64, %rsi
    decl %ecx
    jnz .Lselect_eight_entry
    movdqu %xmm0, (%rdi)
    movdqu %xmm1, 16(%rdi)
    movdqu %xmm2, 32(%rdi)
    movdqu %xmm3, 48(%rdi)
    ret
    .cfi_endproc
.size numz_montgomery_select, .-numz_montgomery_select
.section .note.GNU-stack,"",@progbits
