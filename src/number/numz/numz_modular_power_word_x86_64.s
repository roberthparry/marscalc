/**
 * @file numz_modular_power_word_x86_64.s
 * @brief Complete baseline x86-64 word modular exponentiation with exact Montgomery cancellation.
 *
 * All residues stay in registers. One division converts the reduced base;
 * subsequent products preserve the 129th carry bit explicitly. Exponents may
 * span arbitrarily many borrowed words. The final bounded cancellation needs
 * no correction or division. No allocation, optional ISA or numerical callback
 * is used within the complete function.
 */
.text
.p2align 4
.globl numz_powmod_word_odd
.type numz_powmod_word_odd, @function
numz_powmod_word_odd:
    .cfi_startproc
    xorl %eax, %eax
    cmpq $1, %rcx
    je .Lpower_word_return
    testq %rdx, %rdx
    jne .Lpower_word_nonunit
    movl $1, %eax
    ret
.Lpower_word_nonunit:
    testq %rdi, %rdi
    je .Lpower_word_return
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
    movq %rsi, %r14
    leaq -1(%rdx), %r15
    movl %ebx, %ecx
    andl $255, %ecx
    shrl $1, %ecx
    leaq numz_odd_inverse_bytes(%rip), %rbp
    movzbl (%rbp,%rcx), %ebp
    movl $3, %ecx
.Lpower_word_inverse:
    movq %rbx, %rax
    imulq %rbp, %rax
    negq %rax
    addq $2, %rax
    imulq %rax, %rbp
    decl %ecx
    jne .Lpower_word_inverse
    negq %rbp
    movq %rdi, %rdx
    xorl %eax, %eax
    divq %rbx
    movq %rdx, %r12
    movq %rdx, %r13
    bsrq (%r14,%r15,8), %r11
.Lpower_word_next:
    testq %r11, %r11
    jne .Lpower_word_bit
    testq %r15, %r15
    je .Lpower_word_finish
    decq %r15
    movl $64, %r11d
.Lpower_word_bit:
    decq %r11
    movq %r13, %rax
    mulq %r13
    movq %rax, %r8
    movq %rdx, %r9
    imulq %rbp, %rax
    mulq %rbx
    addq %r8, %rax
    adcq %rdx, %r9
    jc .Lpower_word_square_subtract
    cmpq %rbx, %r9
    jb .Lpower_word_square_ready
.Lpower_word_square_subtract:
    subq %rbx, %r9
.Lpower_word_square_ready:
    movq %r9, %r13
    movq (%r14,%r15,8), %rax
    btq %r11, %rax
    jnc .Lpower_word_next
    movq %r13, %rax
    mulq %r12
    movq %rax, %r8
    movq %rdx, %r9
    imulq %rbp, %rax
    mulq %rbx
    addq %r8, %rax
    adcq %rdx, %r9
    jc .Lpower_word_product_subtract
    cmpq %rbx, %r9
    jb .Lpower_word_product_ready
.Lpower_word_product_subtract:
    subq %rbx, %r9
.Lpower_word_product_ready:
    movq %r9, %r13
    jmp .Lpower_word_next
.Lpower_word_finish:
    movq %r13, %rax
    imulq %rbp, %rax
    mulq %rbx
    cmpq $1, %r13
    sbbq $-1, %rdx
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
.Lpower_word_return:
    ret
    .cfi_endproc
.size numz_powmod_word_odd, .-numz_powmod_word_odd
.section .note.GNU-stack,"",@progbits
