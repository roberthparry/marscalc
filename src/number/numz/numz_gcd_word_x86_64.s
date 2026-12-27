/**
 * @file numz_gcd_word_x86_64.s
 * @brief Complete baseline x86-64 single-word binary GCD with conditional operand selection.
 *
 * Strongly unequal inputs first take one exact remainder. Odd differences
 * then use conditional moves rather than an unpredictable ordering branch.
 * The original common power of two is restored once. Zero inputs, arbitrary
 * unsigned words and all SysV preserved registers require no stack frame.
 * RDX is cleared on return so the two-word native kernel may tail-dispatch
 * an unshifted scalar finish without an additional result wrapper. Reduced
 * odd-divisor inputs enter a second complete entry point: it preserves the
 * same unequal-operand division policy, sharing the binary loop without
 * repeating the proved divisor parity, operand order or common-power checks.
 */
    .text
    .p2align 4
    .globl numz_gcd_word
    .type numz_gcd_word, @function
numz_gcd_word:
    .cfi_startproc
    endbr64
    movq %rsi, %rax
    testq %rdi, %rdi
    jz .Lgcd_word_return
    movq %rdi, %rax
    testq %rsi, %rsi
    jz .Lgcd_word_return
    shrq $6, %rax
    cmpq %rsi, %rax
    jae .Lgcd_word_reduce_left
    movq %rsi, %rax
    shrq $6, %rax
    cmpq %rdi, %rax
    jae .Lgcd_word_reduce_right
.Lgcd_word_start:
    movq %rdi, %r8
    orq %rsi, %r8
    bsfq %r8, %r8
    bsfq %rdi, %rcx
    shrq %cl, %rdi
    bsfq %rsi, %rcx
    shrq %cl, %rsi
.Lgcd_word_loop:
    movq %rsi, %r9
    subq %rdi, %r9
    bsfq %r9, %rcx
    movq %rdi, %rax
    subq %rsi, %rdi
    jz .Lgcd_word_finish
    cmovb %rax, %rsi
    cmovb %r9, %rdi
    shrq %cl, %rdi
    cmpq $1, %rsi
    jne .Lgcd_word_loop
.Lgcd_word_finish:
    movq %rsi, %rax
    movl %r8d, %ecx
    shlq %cl, %rax
.Lgcd_word_return:
    xorl %edx, %edx
    ret
.Lgcd_word_reduce_left:
    cmpq $1, %rsi
    je .Lgcd_word_one
    movq %rdi, %rax
    xorl %edx, %edx
    divq %rsi
    movq %rdx, %rdi
    testq %rdx, %rdx
    jnz .Lgcd_word_start
    movq %rsi, %rax
    ret
.Lgcd_word_reduce_right:
    cmpq $1, %rdi
    je .Lgcd_word_one
    movq %rsi, %rax
    xorl %edx, %edx
    divq %rdi
    movq %rdx, %rsi
    testq %rdx, %rdx
    jnz .Lgcd_word_start
    movq %rdi, %rax
    ret
.Lgcd_word_one:
    movl $1, %eax
    xorl %edx, %edx
    ret
    .cfi_endproc
    .size numz_gcd_word, .-numz_gcd_word
    .section .note.GNU-stack,"",@progbits

    .text
    .p2align 4
    .globl numz_gcd_finish_word
    .hidden numz_gcd_finish_word
    .type numz_gcd_finish_word, @function
numz_gcd_finish_word:
    .cfi_startproc
    endbr64
    movq %rdi, %rax
    testq %rsi, %rsi
    jz .Lbounded_remainder_return
    shrq $6, %rax
    cmpq %rsi, %rax
    jae .Lbounded_remainder_reduce
.Lbounded_remainder_strip:
    bsfq %rsi, %rcx
    shrq %cl, %rsi
    xorl %r8d, %r8d
    jmp .Lgcd_word_loop
.Lbounded_remainder_reduce:
    cmpq $1, %rsi
    je .Lbounded_remainder_one
    movq %rdi, %rax
    xorl %edx, %edx
    divq %rsi
    movq %rsi, %rax
    testq %rdx, %rdx
    jz .Lbounded_remainder_return
    bsfq %rdx, %rcx
    shrq %cl, %rdx
    movq %rdx, %rdi
    jmp .Lbounded_remainder_strip
.Lbounded_remainder_one:
    movl $1, %eax
.Lbounded_remainder_return:
    xorl %edx, %edx
    ret
    .cfi_endproc
    .size numz_gcd_finish_word, .-numz_gcd_finish_word
