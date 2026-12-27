/**
 * @file numz_remainder_word_x86_64.s
 * @brief Complete baseline x86-64 four-word modular folding with exact overflow recovery.
 *
 * Five precomputed radix residues allow independent products for each block.
 * One normalised reciprocal constructs all powers by exact bounded correction.
 * The bounded third accumulator word is folded using the square-radix residue;
 * final bounded division returns the ordinary remainder. Full-width divisors,
 * partial blocks and leading zeroes require no allocation or optional ISA.
 * A second entry accepts prepared radix residues and shares the complete block
 * implementation, including its full-width carry recovery and ordinary remainder.
 */
.text
.p2align 4
.globl numz_remainder_word
.type numz_remainder_word, @function
numz_remainder_word:
    .cfi_startproc
    movq %rdx, %r8
    xorl %eax, %eax
    cmpq $1, %r8
    je .Lfold_return
    testq %rsi, %rsi
    je .Lfold_return
    cmpq $12, %rsi
    jb .Lfold_short
    xorl %ecx, %ecx
.Lfold_save:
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
    testq %rcx, %rcx
    jne .Lfold_prepared
    subq $48, %rsp
    .cfi_def_cfa_offset 104
    bsrq %r8, %rcx
    xorl $63, %ecx
    movq %r8, %r14
    shlq %cl, %r14
    movq %r14, %rdx
    notq %rdx
    movq $-1, %rax
    divq %r14
    movq %rax, %r15
    xorl %r9d, %r9d
    movl $1, %eax
.Lfold_power:
    shlq %cl, %rax
    movq %rax, %rbp
    mulq %r15
    leaq (%rbp,%rdx), %rax
    mulq %r14
    negq %rax
    sbbq %rdx, %rbp
    testq %rbp, %rbp
    jne .Lfold_power_subtract
    cmpq %r14, %rax
    jb .Lfold_power_ready
.Lfold_power_subtract:
    subq %r14, %rax
    sbbq $0, %rbp
    testq %rbp, %rbp
    jne .Lfold_power_subtract
    cmpq %r14, %rax
    jae .Lfold_power_subtract
.Lfold_power_ready:
    shrq %cl, %rax
    movq %rax, (%rsp,%r9,8)
    incq %r9
    cmpq $5, %r9
    jb .Lfold_power
    movq 0(%rsp), %r9
    movq 8(%rsp), %r10
    movq 16(%rsp), %r11
    movq 24(%rsp), %r12
    movq 32(%rsp), %r13
    addq $48, %rsp
    .cfi_def_cfa_offset 56
    jmp .Lfold_process
.Lfold_prepared:
    movq 0(%rcx), %r9
    movq 8(%rcx), %r10
    movq 16(%rcx), %r11
    movq 24(%rcx), %r12
    movq 32(%rcx), %r13
.Lfold_process:
    leaq (%rdi,%rsi,8), %rdi
    movq %rsi, %rcx
    andl $3, %ecx
    subq %rcx, %rsi
    xorl %ebx, %ebx
    xorl %ebp, %ebp
    testq %rcx, %rcx
    je .Lfold_choose
    cmpq $2, %rcx
    ja .Lfold_three
    je .Lfold_two
    movq -8(%rdi), %rbx
    subq $8, %rdi
    jmp .Lfold_choose
.Lfold_two:
    movq -8(%rdi), %rbp
    movq -16(%rdi), %rbx
    subq $16, %rdi
    jmp .Lfold_choose
.Lfold_three:
    /* The first two canonical radix residues sum to less than B, so this prefix cannot overflow. */
    movq -8(%rdi), %rax
    mulq %r10
    movq %rax, %rbx
    movq %rdx, %rbp
    movq -16(%rdi), %rax
    mulq %r9
    addq %rax, %rbx
    adcq %rdx, %rbp
    addq -24(%rdi), %rbx
    adcq $0, %rbp
    subq $24, %rdi
.Lfold_choose:
    movq %r9, %rax
    addq %r10, %rax
    jc .Lfold_block
    addq %r11, %rax
    jc .Lfold_block
    addq %r12, %rax
    jc .Lfold_block
    addq %r13, %rax
    jc .Lfold_block
.p2align 4
.Lfold_block_bounded:
    subq $32, %rdi
    movq (%rdi), %r14
    xorl %r15d, %r15d
    movq 8(%rdi), %rax
    mulq %r9
    addq %rax, %r14
    adcq %rdx, %r15
    movq 16(%rdi), %rax
    mulq %r10
    addq %rax, %r14
    adcq %rdx, %r15
    movq 24(%rdi), %rax
    mulq %r11
    addq %rax, %r14
    adcq %rdx, %r15
    movq %rbx, %rax
    mulq %r12
    addq %rax, %r14
    adcq %rdx, %r15
    movq %rbp, %rax
    mulq %r13
    addq %rax, %r14
    adcq %rdx, %r15
    movq %r14, %rbx
    movq %r15, %rbp
    subq $4, %rsi
    jne .Lfold_block_bounded
    jmp .Lfold_complete
.p2align 4
.Lfold_block:
    subq $32, %rdi
    movq (%rdi), %r14
    xorl %r15d, %r15d
    xorl %ecx, %ecx
    movq 8(%rdi), %rax
    mulq %r9
    addq %rax, %r14
    adcq %rdx, %r15
    adcq $0, %rcx
    movq 16(%rdi), %rax
    mulq %r10
    addq %rax, %r14
    adcq %rdx, %r15
    adcq $0, %rcx
    movq 24(%rdi), %rax
    mulq %r11
    addq %rax, %r14
    adcq %rdx, %r15
    adcq $0, %rcx
    movq %rbx, %rax
    mulq %r12
    addq %rax, %r14
    adcq %rdx, %r15
    adcq $0, %rcx
    movq %rbp, %rax
    mulq %r13
    addq %rax, %r14
    adcq %rdx, %r15
    adcq $0, %rcx
    testq %rcx, %rcx
    je .Lfold_next
    movq %rcx, %rax
    mulq %r10
    addq %rax, %r14
    adcq %rdx, %r15
    jnc .Lfold_next
    addq %r10, %r14
    adcq $0, %r15
.Lfold_next:
    movq %r14, %rbx
    movq %r15, %rbp
    subq $4, %rsi
    jne .Lfold_block
.Lfold_complete:
    movq %rbp, %rdx
    cmpq %r8, %rdx
    jb .Lfold_final
    movq %rdx, %rax
    xorl %edx, %edx
    divq %r8
.Lfold_final:
    movq %rbx, %rax
    divq %r8
    movq %rdx, %rax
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
.Lfold_short:
    leaq (%rdi,%rsi,8), %rdi
    xorl %edx, %edx
.Lfold_short_word:
    movq -8(%rdi), %rax
    divq %r8
    subq $8, %rdi
    decq %rsi
    jne .Lfold_short_word
    movq %rdx, %rax
.Lfold_return:
    ret
    .cfi_endproc
.size numz_remainder_word, .-numz_remainder_word

.p2align 4
.globl numz_remainder_folded_words
.type numz_remainder_folded_words, @function
numz_remainder_folded_words:
    .cfi_startproc
    movq %rdx, %r8
    xorl %eax, %eax
    cmpq $1, %r8
    je .Lfold_return
    testq %rsi, %rsi
    je .Lfold_return
    cmpq $4, %rsi
    jb .Lfold_short
    jmp .Lfold_save
    .cfi_endproc
.size numz_remainder_folded_words, .-numz_remainder_folded_words
.section .note.GNU-stack,"",@progbits
