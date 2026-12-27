/**
 * @file numz_gcd_pair_x86_64.s
 * @brief Independent complete SysV x86-64 binary GCD for two-word magnitudes.
 *
 * Explicit odd 128-bit values reduce by subtraction, conditional selection and
 * trailing-zero removal. Unshifted scalar tails reuse the native word kernel;
 * shifted tails retain their common factor through a local scalar loop. The routine
 * uses only caller-saved registers and baseline instructions, with no calls,
 * stack storage, inline assembly, generated macros or numerical dependencies.
 * Arguments are left low/high then right low/high; both high words are non-zero.
 * The by-value result returns low in RAX and high in RDX.
 */
.text
.p2align 4
.globl numz_gcd_pair
.type numz_gcd_pair, @function
numz_gcd_pair:
    .cfi_startproc
    endbr64
    movq %rdi, %r8
    movq %rsi, %r9
    movq %rdx, %r10
    movq %rcx, %r11
    movq %r8, %rax
    orq %r10, %rax
    jz .Lgcd_pair_common_high
    bsfq %rax, %rsi
.Lgcd_pair_strip_left:
    testq %r8, %r8
    jz .Lgcd_pair_left_high
    bsfq %r8, %rcx
    shrdq %cl, %r9, %r8
    shrq %cl, %r9
.Lgcd_pair_strip_right:
    testq %r10, %r10
    jz .Lgcd_pair_right_high
    bsfq %r10, %rcx
    shrdq %cl, %r11, %r10
    shrq %cl, %r11
.Lgcd_pair_loop:
    movq %r9, %rdi
    orq %r11, %rdi
    jz .Lgcd_pair_scalar
.Lgcd_pair_reduce:
    movq %r8, %rax
    movq %r9, %rdx
    subq %r10, %rax
    sbbq %r11, %rdx
    cmovb %r8, %r10
    cmovb %r9, %r11
    sbbq %rdi, %rdi
    /* A non-zero low difference makes conditional negation of its high word
     * a complement only. The raw difference has the same trailing zeroes. */
    bsfq %rax, %rcx
    jz .Lgcd_pair_zero_low
    xorq %rdi, %rdx
    xorq %rdi, %rax
    subq %rdi, %rax
    movq %rax, %r8
    movq %rdx, %r9
    /* The operands are odd, so this non-zero difference has a shift in 1..63. */
    shrq %cl, %r8
    movq %r9, %rdi
    shrq %cl, %r9
    negq %rcx
    shlq %cl, %rdi
    orq %rdi, %r8
.Lgcd_pair_after_shift:
    testq %r11, %r11
    jnz .Lgcd_pair_reduce
    cmpq $1, %r10
    je .Lgcd_pair_result
    testq %r9, %r9
    jnz .Lgcd_pair_word_division_check
    jmp .Lgcd_pair_scalar

.p2align 4
.Lgcd_pair_scalar:
    testl %esi, %esi
    jz .Lgcd_pair_word_tail
.Lgcd_pair_scalar_shifted:
    cmpq $1, %r10
    je .Lgcd_pair_result
    movq %r10, %rdx
    subq %r8, %rdx
    bsfq %rdx, %rcx
    jz .Lgcd_pair_result
    movq %r8, %rax
    subq %r10, %rax
    cmovb %r8, %r10
    cmovb %rdx, %rax
    shrq %cl, %rax
    movq %rax, %r8
    movq %r10, %rdx
    subq %r8, %rdx
    bsfq %rdx, %rcx
    jz .Lgcd_pair_result
    movq %r8, %rax
    subq %r10, %rax
    cmovb %r8, %r10
    cmovb %rdx, %rax
    shrq %cl, %rax
    movq %rax, %r8
    jmp .Lgcd_pair_scalar_shifted

.Lgcd_pair_result:
    movq %r10, %rax
    movq %r11, %rdx
    testl %esi, %esi
    jz .Lgcd_pair_return
    movl %esi, %ecx
    cmpl $64, %esi
    jae .Lgcd_pair_result_high
    shldq %cl, %rax, %rdx
    shlq %cl, %rax
.Lgcd_pair_return:
    ret
.Lgcd_pair_result_high:
    movq %rax, %rdx
    shlq %cl, %rdx
    xorl %eax, %eax
    ret

.Lgcd_pair_common_high:
    movq %r9, %rax
    orq %r11, %rax
    bsfq %rax, %rsi
    addl $64, %esi
    jmp .Lgcd_pair_strip_left
.Lgcd_pair_left_high:
    bsfq %r9, %rcx
    movq %r9, %r8
    shrq %cl, %r8
    xorl %r9d, %r9d
    jmp .Lgcd_pair_strip_right
.Lgcd_pair_right_high:
    bsfq %r11, %rcx
    movq %r11, %r10
    shrq %cl, %r10
    xorl %r11d, %r11d
    jmp .Lgcd_pair_loop
.Lgcd_pair_difference_high:
    testq %rdx, %rdx
    jz .Lgcd_pair_result
    bsfq %rdx, %rcx
    movq %rdx, %r8
    shrq %cl, %r8
    xorl %r9d, %r9d
    jmp .Lgcd_pair_after_shift
.Lgcd_pair_zero_low:
    xorq %rdi, %rdx
    subq %rdi, %rdx
    jmp .Lgcd_pair_difference_high
.Lgcd_pair_word_division_check:
    /* When the remaining double word exceeds 64 times the odd scalar, one
     * exact remainder replaces several full-width binary reductions. */
    movq %r10, %rax
    shrq $58, %rax
    cmpq %rax, %r9
    jbe .Lgcd_pair_reduce
    movq %r9, %rdx
    cmpq %r10, %rdx
    jb .Lgcd_pair_word_remainder
    movq %rdx, %rax
    xorl %edx, %edx
    divq %r10
.Lgcd_pair_word_remainder:
    movq %r8, %rax
    divq %r10
    testq %rdx, %rdx
    jz .Lgcd_pair_result
    bsfq %rdx, %rcx
    shrq %cl, %rdx
    movq %rdx, %r8
    xorl %r9d, %r9d
    jmp .Lgcd_pair_scalar
.Lgcd_pair_word_tail:
    movq %r8, %rdi
    movq %r10, %rsi
    jmp numz_gcd_word
    .cfi_endproc
.size numz_gcd_pair, .-numz_gcd_pair
.section .note.GNU-stack,"",@progbits
