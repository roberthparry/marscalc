/**
 * @file numz_remainder_pair_x86_64.s
 * @brief Complete baseline x86-64 streaming remainder for a two-word divisor.
 *
 * Normalisation happens once. The current remainder stays in registers while
 * exact trial correction consumes each borrowed input word. Neither quotient
 * digits nor copied dividends are written. Already normalised divisors seed
 * their first two digits directly and select an unshifted digit loop once.
 * Normalised spans of two through four words use a bounded, unshifted path
 * with one preserved cursor register. Other spans retain the streaming loop
 * and its six preserved registers. Zero-length input is valid.
 */
    .text
    .p2align 4
    .globl numz_remainder_pair
    .type numz_remainder_pair, @function
numz_remainder_pair:
    .cfi_startproc
    endbr64
    testq %rsi, %rsi
    jz .Lpair_remainder_empty
    cmpq $1, %rsi
    je .Lpair_remainder_single
    cmpq $4, %rsi
    ja .Lpair_remainder_general
    testq %rcx, %rcx
    jns .Lpair_remainder_general
    pushq %r12
    .cfi_adjust_cfa_offset 8
    .cfi_offset %r12, -16
    movq %rdx, %r10
    movq %rcx, %r11
    leaq -8(%rdi,%rsi,8), %r12
    movq (%r12), %rdx
    movq -8(%r12), %r9
    /* A top-bit-set divisor is at least half the two-word radix, so the
     * first pair needs at most one subtraction before streaming lower words. */
    cmpq %r11, %rdx
    jb .Lpair_short_seeded
    ja .Lpair_short_seed_subtract
    cmpq %r10, %r9
    jb .Lpair_short_seeded
.Lpair_short_seed_subtract:
    subq %r10, %r9
    sbbq %r11, %rdx
.Lpair_short_seeded:
    subq $16, %r12
    cmpq $2, %rsi
    je .Lpair_short_done
.Lpair_short_digit:
    movq (%r12), %rsi
    cmpq %r11, %rdx
    je .Lpair_short_maximum
    testq %rdx, %rdx
    jnz .Lpair_short_estimate
    cmpq %r11, %r9
    jb .Lpair_short_no_quotient
.Lpair_short_estimate:
    movq %r9, %rax
    divq %r11
    movq %rax, %rcx
    movq %rdx, %r9
.Lpair_short_correct:
    movq %rcx, %rax
    mulq %r10
    cmpq %r9, %rdx
    jb .Lpair_short_subtract
    ja .Lpair_short_decrease
    cmpq %rsi, %rax
    jbe .Lpair_short_subtract
.Lpair_short_decrease:
    decq %rcx
    addq %r11, %r9
    jnc .Lpair_short_correct
    jmp .Lpair_short_product
.Lpair_short_maximum:
    movq $-1, %rcx
    addq %r11, %r9
    jnc .Lpair_short_correct
.Lpair_short_product:
    movq %rcx, %rax
    mulq %r10
.Lpair_short_subtract:
    subq %rax, %rsi
    sbbq %rdx, %r9
    movq %r9, %rdx
    movq %rsi, %r9
    jmp .Lpair_short_next
.Lpair_short_no_quotient:
    movq %r9, %rdx
    movq %rsi, %r9
.Lpair_short_next:
    subq $8, %r12
    cmpq %rdi, %r12
    jae .Lpair_short_digit
.Lpair_short_done:
    movq %r9, %rax
    popq %r12
    .cfi_restore %r12
    .cfi_adjust_cfa_offset -8
    ret
.Lpair_remainder_general:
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
    leaq -8(%rdi,%rsi,8), %r12
    movq %rsi, %r13
    movq %rdx, %r15
    movq %rcx, %r14
    bsrq %r14, %rcx
    xorl $63, %ecx
    movl %ecx, %ebx
    shldq %cl, %r15, %r14
    shlq %cl, %r15
    xorl %r8d, %r8d
    xorl %r9d, %r9d
    leaq .Lpair_remainder_digit(%rip), %rdi
    testl %ebx, %ebx
    jz .Lpair_remainder_seed
    movq (%r12), %r9
    negl %ecx
    shrq %cl, %r9
    jmp .Lpair_remainder_digit
.Lpair_remainder_seed:
    movq (%r12), %r8
    movq -8(%r12), %r9
    cmpq %r14, %r8
    jb .Lpair_remainder_seed_ready
    ja .Lpair_remainder_seed_subtract
    cmpq %r15, %r9
    jb .Lpair_remainder_seed_ready
.Lpair_remainder_seed_subtract:
    subq %r15, %r9
    sbbq %r14, %r8
.Lpair_remainder_seed_ready:
    subq $16, %r12
    subq $2, %r13
    jz .Lpair_remainder_done
    leaq .Lpair_remainder_unshifted(%rip), %rdi
.Lpair_remainder_unshifted:
    endbr64
    movq (%r12), %r10
    jmp .Lpair_remainder_trial
.Lpair_remainder_digit:
    endbr64
    movq (%r12), %r10
    xorl %eax, %eax
    cmpq $1, %r13
    je .Lpair_remainder_shift
    movq -8(%r12), %rax
.Lpair_remainder_shift:
    movl %ebx, %ecx
    shldq %cl, %rax, %r10
.Lpair_remainder_trial:
    cmpq %r14, %r8
    je .Lpair_remainder_maximum
    testq %r8, %r8
    jnz .Lpair_remainder_estimate
    cmpq %r14, %r9
    jb .Lpair_remainder_no_quotient
.Lpair_remainder_estimate:
    movq %r8, %rdx
    movq %r9, %rax
    divq %r14
    movq %rax, %rbp
    movq %rdx, %r11
.Lpair_remainder_correct:
    movq %rbp, %rax
    mulq %r15
    cmpq %r11, %rdx
    jb .Lpair_remainder_subtract
    ja .Lpair_remainder_decrease
    cmpq %r10, %rax
    jbe .Lpair_remainder_subtract
.Lpair_remainder_decrease:
    decq %rbp
    addq %r14, %r11
    jnc .Lpair_remainder_correct
    jmp .Lpair_remainder_product
.Lpair_remainder_maximum:
    movq $-1, %rbp
    movq %r9, %r11
    addq %r14, %r11
    jnc .Lpair_remainder_correct
.Lpair_remainder_product:
    movq %rbp, %rax
    mulq %r15
.Lpair_remainder_subtract:
    subq %rax, %r10
    sbbq %rdx, %r11
    movq %r11, %r8
    movq %r10, %r9
    jmp .Lpair_remainder_next
.Lpair_remainder_no_quotient:
    movq %r9, %r8
    movq %r10, %r9
.Lpair_remainder_next:
    subq $8, %r12
    decq %r13
    jz .Lpair_remainder_done
    jmp *%rdi
.Lpair_remainder_done:
    movl %ebx, %ecx
    shrdq %cl, %r8, %r9
    shrq %cl, %r8
    movq %r9, %rax
    movq %r8, %rdx
    popq %r15
    .cfi_restore %r15
    .cfi_adjust_cfa_offset -8
    popq %r14
    .cfi_restore %r14
    .cfi_adjust_cfa_offset -8
    popq %r13
    .cfi_restore %r13
    .cfi_adjust_cfa_offset -8
    popq %r12
    .cfi_restore %r12
    .cfi_adjust_cfa_offset -8
    popq %rbp
    .cfi_restore %rbp
    .cfi_adjust_cfa_offset -8
    popq %rbx
    .cfi_restore %rbx
    .cfi_adjust_cfa_offset -8
    ret
.Lpair_remainder_empty:
    xorl %eax, %eax
    xorl %edx, %edx
    ret
.Lpair_remainder_single:
    movq (%rdi), %rax
    xorl %edx, %edx
    ret
    .cfi_endproc
    .size numz_remainder_pair, .-numz_remainder_pair
    .section .note.GNU-stack,"",@progbits
