/**
 * @file numz_symbols_x86_64.s
 * @brief Baseline x86-64 quadratic reciprocity with alternating positive reductions.
 *
 * Double-word magnitudes stay odd and unshifted. Alternating reduction loops
 * retain the denominator until the direction changes, avoiding full-width
 * conditional negation and repeated operand exchanges. Single-word tails cache
 * denominator sign factors across alternating reductions. No allocation, external call, optional
 * instruction extension or preserved-register frame is required.
 * Reciprocity consumes shift parity before destructive count changes, removing
 * count copies and a shared-tail jump. Whole-word shifts contribute even parity.
 */
.text
.p2align 4
.globl numz_jacobi_pair_native
.type numz_jacobi_pair_native, @function
numz_jacobi_pair_native:
    .cfi_startproc
    movq %rdx, %r10
    movq %rcx, %r11
    movq %r10, %rax
    subq $1, %rax
    orq %r11, %rax
    jz .Lsymbol_answer
    movq %rdi, %rax
    orq %rsi, %rax
    jz .Lsymbol_common
    testq %rdi, %rdi
    jz .Lsymbol_initial_high
    bsfq %rdi, %rcx
    testl %ecx, %ecx
    jz .Lsymbol_initial_sign
    movq %rsi, %rdx
    movl %ecx, %eax
    shrq %cl, %rdi
    shrq %cl, %rsi
    negl %ecx
    shlq %cl, %rdx
    orq %rdx, %rdi
    movl %eax, %ecx
    jmp .Lsymbol_initial_sign
.Lsymbol_initial_high:
    bsfq %rsi, %rcx
    movq %rsi, %rdi
    shrq %cl, %rdi
    xorl %esi, %esi
    addl $64, %ecx
.Lsymbol_initial_sign:
    leaq 2(%r10), %r9
    shrq $2, %r9
    movl %r9d, %eax
    andl %ecx, %eax
    xorl %eax, %r8d
    testq %rsi, %rsi
    jz .Lsymbol_a
    testq %r11, %r11
    jz .Lsymbol_a
    cmpq %r11, %rsi
    ja .Lsymbol_reduce_a
.p2align 4
.Lsymbol_a:
    testq %rsi, %rsi
    jnz .Lsymbol_a_compare
    testq %r11, %r11
    jz .Lsymbol_word_start
    cmpq $1, %rdi
    je .Lsymbol_answer
    movq %rdi, %rax
    movq %r10, %rdi
    movq %r11, %rsi
    movq %rax, %r10
    jmp .Lsymbol_word_division
.Lsymbol_a_compare:
    testq %r11, %r11
    jz .Lsymbol_word_division_ready
    cmpq %r11, %rsi
    ja .Lsymbol_subtract_a
    jb .Lsymbol_turn_b
    cmpq %r10, %rdi
    ja .Lsymbol_subtract_a
    je .Lsymbol_common
.Lsymbol_turn_b:
    movq %rdi, %rax
    andq %r10, %rax
    shrq $1, %rax
    xorl %eax, %r8d
    leaq 2(%rdi), %r9
    shrq $2, %r9
    jmp .Lsymbol_reduce_b
.Lsymbol_reduce_a:
    movq %rsi, %rax
    shrq $6, %rax
    cmpq %r11, %rax
    jae .Lsymbol_quotient_a
.Lsymbol_subtract_a:
    subq %r10, %rdi
    sbbq %r11, %rsi
.Lsymbol_strip_a:
    bsfq %rdi, %rcx
    jz .Lsymbol_a_high
    movl %r9d, %eax
    andl %ecx, %eax
    xorl %eax, %r8d
    movq %rsi, %rdx
    shrq %cl, %rdi
    shrq %cl, %rsi
    negl %ecx
    shlq %cl, %rdx
    orq %rdx, %rdi
    jmp .Lsymbol_a
.Lsymbol_a_high:
    bsfq %rsi, %rcx
    jz .Lsymbol_common
    movq %rsi, %rdi
    shrq %cl, %rdi
    xorl %esi, %esi
.Lsymbol_a_sign:
    movl %r9d, %eax
    andl %ecx, %eax
    xorl %eax, %r8d
    jmp .Lsymbol_a
.p2align 4
.Lsymbol_b:
    testq %r11, %r11
    jnz .Lsymbol_b_compare
    testq %rsi, %rsi
    jz .Lsymbol_word_swap
    cmpq $1, %r10
    je .Lsymbol_answer
    jmp .Lsymbol_word_division
.Lsymbol_b_compare:
    testq %rsi, %rsi
    jz .Lsymbol_bind_word_b
    cmpq %rsi, %r11
    ja .Lsymbol_subtract_b
    jb .Lsymbol_turn_a
    cmpq %rdi, %r10
    ja .Lsymbol_subtract_b
    je .Lsymbol_common
.Lsymbol_turn_a:
    movq %rdi, %rax
    andq %r10, %rax
    shrq $1, %rax
    xorl %eax, %r8d
    leaq 2(%r10), %r9
    shrq $2, %r9
    jmp .Lsymbol_reduce_a
.Lsymbol_reduce_b:
    movq %r11, %rax
    shrq $6, %rax
    cmpq %rsi, %rax
    jae .Lsymbol_quotient_b
.Lsymbol_subtract_b:
    subq %rdi, %r10
    sbbq %rsi, %r11
.Lsymbol_strip_b:
    bsfq %r10, %rcx
    jz .Lsymbol_b_high
    movl %r9d, %eax
    andl %ecx, %eax
    xorl %eax, %r8d
    movq %r11, %rdx
    shrq %cl, %r10
    shrq %cl, %r11
    negl %ecx
    shlq %cl, %rdx
    orq %rdx, %r10
    jmp .Lsymbol_b
.Lsymbol_b_high:
    bsfq %r11, %rcx
    jz .Lsymbol_common
    movq %r11, %r10
    shrq %cl, %r10
    xorl %r11d, %r11d
.Lsymbol_b_sign:
    movl %r9d, %eax
    andl %ecx, %eax
    xorl %eax, %r8d
    jmp .Lsymbol_b
.Lsymbol_quotient_a:
    movq %rsi, %rax
    leaq 1(%r11), %rcx
    xorl %edx, %edx
    divq %rcx
    movq %rax, %rcx
    movq %r10, %rax
    mulq %rcx
    imulq %r11, %rcx
    addq %rcx, %rdx
    subq %rax, %rdi
    sbbq %rdx, %rsi
    movq %rsi, %rax
    shrq $6, %rax
    cmpq %r11, %rax
    jae .Lsymbol_quotient_a
    testb $1, %dil
    jnz .Lsymbol_a
    jmp .Lsymbol_strip_a
.Lsymbol_quotient_b:
    movq %r11, %rax
    leaq 1(%rsi), %rcx
    xorl %edx, %edx
    divq %rcx
    movq %rax, %rcx
    movq %rdi, %rax
    mulq %rcx
    imulq %rsi, %rcx
    addq %rcx, %rdx
    subq %rax, %r10
    sbbq %rdx, %r11
    movq %r11, %rax
    shrq $6, %rax
    cmpq %rsi, %rax
    jae .Lsymbol_quotient_b
    testb $1, %r10b
    jnz .Lsymbol_b
    jmp .Lsymbol_strip_b
.Lsymbol_bind_word_b:
    movq %rdi, %rax
    movq %r10, %rdi
    movq %r11, %rsi
    movq %rax, %r10
    jmp .Lsymbol_word_division_ready
.Lsymbol_word_swap:
    xchgq %rdi, %r10
    jmp .Lsymbol_word_start
.Lsymbol_word_division:
    movq %rdi, %rax
    andq %r10, %rax
    shrq $1, %rax
    xorl %eax, %r8d
.Lsymbol_word_division_ready:
    movq %rsi, %rax
    cmpq %r10, %rsi
    jb .Lsymbol_word_division_low
    xorl %edx, %edx
    divq %r10
    movq %rdx, %rsi
.Lsymbol_word_division_low:
    movq %rdi, %rax
    movq %rsi, %rdx
    divq %r10
    movq %rdx, %rdi
    testq %rdi, %rdi
    jz .Lsymbol_common
    bsfq %rdi, %rcx
    shrq %cl, %rdi
    leaq 2(%r10), %rax
    shrq $2, %rax
    andl %ecx, %eax
    xorl %eax, %r8d
.Lsymbol_word_start:
    cmpq $1, %r10
    je .Lsymbol_answer
    cmpq $1, %rdi
    je .Lsymbol_answer
    cmpq %r10, %rdi
    jb .Lsymbol_word_turn_b
.Lsymbol_word_cache_b:
    leaq 2(%r10), %r9
    shrq $2, %r9
    movq %rdi, %rax
    shrq $6, %rax
    cmpq %r10, %rax
    jae .Lsymbol_word_remainder_a
.p2align 4
.Lsymbol_word_a:
    subq %r10, %rdi
    jz .Lsymbol_common
.Lsymbol_word_strip_a:
    bsfq %rdi, %rcx
    shrq %cl, %rdi
    movl %r9d, %eax
    andl %ecx, %eax
    xorl %eax, %r8d
    cmpq $1, %rdi
    je .Lsymbol_answer
    cmpq %r10, %rdi
    jae .Lsymbol_word_a
.Lsymbol_word_turn_b:
    movq %rdi, %rax
    andq %r10, %rax
    shrq $1, %rax
    xorl %eax, %r8d
    leaq 2(%rdi), %r9
    shrq $2, %r9
    movq %r10, %rax
    shrq $6, %rax
    cmpq %rdi, %rax
    jae .Lsymbol_word_remainder_b
.p2align 4
.Lsymbol_word_b:
    subq %rdi, %r10
    jz .Lsymbol_common
.Lsymbol_word_strip_b:
    bsfq %r10, %rcx
    shrq %cl, %r10
    movl %r9d, %eax
    andl %ecx, %eax
    xorl %eax, %r8d
    cmpq $1, %r10
    je .Lsymbol_answer
    cmpq %rdi, %r10
    jae .Lsymbol_word_b
    movq %rdi, %rax
    andq %r10, %rax
    shrq $1, %rax
    xorl %eax, %r8d
    jmp .Lsymbol_word_cache_b
.Lsymbol_word_remainder_a:
    movq %rdi, %rax
    xorl %edx, %edx
    divq %r10
    movq %rdx, %rdi
    testq %rdi, %rdi
    jnz .Lsymbol_word_strip_a
    jmp .Lsymbol_common
.Lsymbol_word_remainder_b:
    movq %r10, %rax
    xorl %edx, %edx
    divq %rdi
    movq %rdx, %r10
    testq %r10, %r10
    jnz .Lsymbol_word_strip_b
    jmp .Lsymbol_common
.Lsymbol_answer:
    andl $1, %r8d
    movl $1, %eax
    addl %r8d, %r8d
    subl %r8d, %eax
    ret
.Lsymbol_common:
    xorl %eax, %eax
    ret
    .cfi_endproc
.size numz_jacobi_pair_native, .-numz_jacobi_pair_native

.p2align 4
.globl numz_jacobi_word_native
.type numz_jacobi_word_native, @function
numz_jacobi_word_native:
    .cfi_startproc
    movq %rsi, %r10
    movl %edx, %r8d
    cmpq $1, %rsi
    je .Lsymbol_answer
    testq %rdi, %rdi
    jz .Lsymbol_common
    bsfq %rdi, %rcx
    shrq %cl, %rdi
    leaq 2(%r10), %rax
    shrq $2, %rax
    andl %ecx, %eax
    xorl %eax, %r8d
    jmp .Lsymbol_word_start
    .cfi_endproc
.size numz_jacobi_word_native, .-numz_jacobi_word_native
.section .note.GNU-stack,"",@progbits
