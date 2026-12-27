/**
 * @file numz_gcd_residue_x86_64.s
 * @brief Complete baseline x86-64 exact odd-word cancellation kernel for GCD.
 *
 * Three unrolled Newton steps extend an exact shared byte seed to the full
 * word radix. The first two need only native 32-bit products; independent
 * doubling overlaps the square-product chain in each refinement.
 * Low-word cancellation then needs two products and one subtraction borrow
 * per word. The scaled, negated residue preserves GCD; no division, allocation,
 * optional instruction-set extension or borrowed-input mutation is required.
 */
.text
.p2align 4
.globl numz_gcd_odd_residue
.type numz_gcd_odd_residue, @function
numz_gcd_odd_residue:
    .cfi_startproc
    movq %rdx, %r8
    movq (%rdi), %r10
    movl %edx, %ecx
    andl $255, %ecx
    shrl $1, %ecx
    leaq numz_odd_inverse_bytes(%rip), %r9
    movzbl (%r9,%rcx), %r9d
    leal (%r9,%r9), %ecx
    imull %r9d, %r9d
    imull %r8d, %r9d
    subl %r9d, %ecx
    leal (%rcx,%rcx), %eax
    imull %ecx, %ecx
    imull %r8d, %ecx
    subl %ecx, %eax
    leaq (%rax,%rax), %r9
    imulq %rax, %rax
    imulq %r8, %rax
    subq %rax, %r9
    movq %r10, %rax
    imulq %r9, %rax
    mulq %r8
    movq %rdx, %r10
    addq $8, %rdi
    decq %rsi
    jz .Lresidue_done
.p2align 4
.Lresidue_word:
    movq (%rdi), %rax
    xorl %ecx, %ecx
    subq %r10, %rax
    setc %cl
    imulq %r9, %rax
    mulq %r8
    leaq (%rdx,%rcx), %r10
    addq $8, %rdi
    decq %rsi
    jne .Lresidue_word
.Lresidue_done:
    movq %r10, %rax
    ret
    .cfi_endproc
.size numz_gcd_odd_residue, .-numz_gcd_odd_residue
.section .note.GNU-stack,"",@progbits
