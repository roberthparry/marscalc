/**
 * @file number_step522_pair_residue.s
 * @brief Complete baseline x86-64 two-word odd cancellation with a bounded carry chain.
 *
 * Three inverse refinements use 2*v-d*v*v, allowing the doubling to overlap
 * the multiply chain before the word loop. The high half of the low
 * product plus its subtraction borrow cannot overflow a word. Combining the
 * old high carry then needs only one saved overflow bit before the high product.
 * One preserved register holds the quotient; no division, allocation, borrowed
 * input mutation or optional processor instruction is used. Return RAX/RDX
 * is the exact scaled residue, strictly below the odd unsigned divisor.
 */
    .text
    .p2align 4
    .globl numz_gcd_odd_pair_residue
    .type numz_gcd_odd_pair_residue, @function
numz_gcd_odd_pair_residue:
    .cfi_startproc
    endbr64
    testq %rsi, %rsi
    jz .Lgcd_pair_residue_empty
    pushq %rbx
    .cfi_adjust_cfa_offset 8
    .cfi_offset %rbx, -16
    movq %rdx, %r8
    movq %rcx, %r9
    leaq (%rdi,%rsi,8), %rsi
    movl %r8d, %eax
    andl $255, %eax
    shrl $1, %eax
    leaq numz_odd_inverse_bytes(%rip), %rdx
    movzbl (%rdx,%rax), %r10d
    movq %r10, %rax
    imulq %r10, %rax
    imulq %r8, %rax
    leaq (%r10,%r10), %r10
    subq %rax, %r10
    movq %r10, %rax
    imulq %r10, %rax
    imulq %r8, %rax
    leaq (%r10,%r10), %r10
    subq %rax, %r10
    movq %r10, %rax
    imulq %r10, %rax
    imulq %r8, %rax
    leaq (%r10,%r10), %r10
    subq %rax, %r10
    xorl %r11d, %r11d
    xorl %ecx, %ecx
    .p2align 4
.Lgcd_pair_residue_word:
    movq (%rdi), %rax
    subq %r11, %rax
    setc %r11b
    movzbl %r11b, %r11d
    imulq %r10, %rax
    movq %rax, %rbx
    mulq %r8
    addq %r11, %rdx
    addq %rcx, %rdx
    movq %rdx, %r11
    setc %cl
    movzbl %cl, %ecx
    movq %rbx, %rax
    mulq %r9
    addq %r11, %rax
    adcq %rcx, %rdx
    movq %rax, %r11
    movq %rdx, %rcx
    addq $8, %rdi
    cmpq %rsi, %rdi
    jne .Lgcd_pair_residue_word
    movq %r11, %rax
    movq %rcx, %rdx
    popq %rbx
    .cfi_restore %rbx
    .cfi_adjust_cfa_offset -8
    ret
.Lgcd_pair_residue_empty:
    xorl %eax, %eax
    xorl %edx, %edx
    ret
    .cfi_endproc
    .size numz_gcd_odd_pair_residue, .-numz_gcd_odd_pair_residue
    .section .note.GNU-stack,"",@progbits
