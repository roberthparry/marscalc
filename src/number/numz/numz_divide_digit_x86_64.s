/*
 * @file numz_divide_digit_x86_64.s
 * @brief Baseline SysV bounded quotient digits and short unsigned word-division spans.
 *
 * The caller proves high<divisor, so unsigned DIV returns the exact one-word
 * quotient and remainder without overflow. The scalar result uses RAX/RDX.
 * The general span entry keeps the exact remainder in RDX between digits, eliminating intermediate
 * call frames. Divisors from two through 65535 and at least three words select the shared exact
 * reciprocal reduction. Exact input/output aliasing is safe because both paths read from high to low.
 * No frame, saved registers, optional instructions or source macros are needed. numz_divide.h
 * declares the private digit kernel; number_integer.h controls the Number span entry.
 */
.text
.p2align 4
.globl numz_divide_digit
.type numz_divide_digit, @function
numz_divide_digit:
    .cfi_startproc
    endbr64
    movq %rdx, %rcx
    movq %rsi, %rax
    movq %rdi, %rdx
    divq %rcx
    ret
    .cfi_endproc
.size numz_divide_digit, .-numz_divide_digit

.p2align 4
.hidden num_integer_divide_word_span
.globl num_integer_divide_word_span
.type num_integer_divide_word_span, @function
num_integer_divide_word_span:
    .cfi_startproc
    endbr64
    cmpq $3, %rdx
    jb .Ldivide_span_general
    leaq -2(%rcx), %rax
    cmpq $65533, %rax
    jbe numz_divide_small_span
.Ldivide_span_general:
    movq %rcx, %r8
    movq %rdx, %rcx
    xorl %edx, %edx
    testq %rcx, %rcx
    jz .Ldivide_span_done
    movq -8(%rsi,%rcx,8), %rax
    cmpq %r8, %rax
    jae .Ldivide_span_next
    decq %rcx
    movq %rax, %rdx
    movq $0, (%rdi,%rcx,8)
    testq %rcx, %rcx
    jz .Ldivide_span_done
.Ldivide_span_next:
    decq %rcx
    movq (%rsi,%rcx,8), %rax
    divq %r8
    movq %rax, (%rdi,%rcx,8)
    testq %rcx, %rcx
    jnz .Ldivide_span_next
.Ldivide_span_done:
    movq %rdx, %rax
    ret
    .cfi_endproc
.size num_integer_divide_word_span, .-num_integer_divide_word_span
.section .note.GNU-stack,"",@progbits
