/*
 * @file numz_root_x86_64.s
 * @brief Complete baseline SysV exact word and two-word integer square roots.
 *
 * SSE2 supplies word seeds; extended precision supplies two-word seeds. Unsigned
 * integer squares verify both neighbours. The original x87 control word is restored
 * before correction; an already suitable precision setting is left untouched, and no hardware rounding
 * direction is changed. Only bounded automatic scratch is used; there is no optional ISA, source macro,
 * persistent storage or external numerical implementation.
 */
.text
.p2align 4
.globl numz_isqrt_word
.type numz_isqrt_word, @function
numz_isqrt_word:
    .cfi_startproc
    endbr64
    pxor %xmm0, %xmm0
    cvtsi2sdq %rdi, %xmm0
    testq %rdi, %rdi
    jns .Lroot_word_seed
    addsd .Lroot_two64(%rip), %xmm0
.Lroot_word_seed:
    sqrtsd %xmm0, %xmm0
    cvttsd2siq %xmm0, %r8
.Lroot_word_square:
    movq %r8, %rax
    mulq %r8
    testq %rdx, %rdx
    jnz .Lroot_word_down
    cmpq %rdi, %rax
    ja .Lroot_word_down
    leaq 1(%r8), %rax
    mulq %rax
    testq %rdx, %rdx
    jnz .Lroot_word_done
    cmpq %rdi, %rax
    ja .Lroot_word_done
    incq %r8
    jmp .Lroot_word_square
.Lroot_word_down:
    decq %r8
    jmp .Lroot_word_square
.Lroot_word_done:
    movq %r8, %rax
    ret
    .cfi_endproc
.size numz_isqrt_word, .-numz_isqrt_word

.p2align 4
.globl numz_isqrt_pair
.type numz_isqrt_pair, @function
numz_isqrt_pair:
    .cfi_startproc
    endbr64
    testq %rsi, %rsi
    jz numz_isqrt_word
    cmpq $-1, %rsi
    je .Lroot_pair_max
    subq $32, %rsp
    .cfi_adjust_cfa_offset 32
    movq %rsi, 8(%rsp)
    movq %rdi, 16(%rsp)
    fnstcw (%rsp)
    movzwl (%rsp), %eax
    xorl %r10d, %r10d
    movl %eax, %r11d
    andl $0x300, %r11d
    cmpl $0x300, %r11d
    je .Lroot_pair_extended_begin
    incl %r10d
    orw $0x300, %ax
    movw %ax, 2(%rsp)
    fldcw 2(%rsp)
.Lroot_pair_extended_begin:
    fildq 8(%rsp)
    testq %rsi, %rsi
    jns .Lroot_pair_extended_low
    faddl .Lroot_two64(%rip)
.Lroot_pair_extended_low:
    fmull .Lroot_two64(%rip)
    fildq 16(%rsp)
    testq %rdi, %rdi
    jns .Lroot_pair_extended_sum
    faddl .Lroot_two64(%rip)
.Lroot_pair_extended_sum:
    faddp
    fsqrt
    fldl .Lroot_two64(%rip)
    fucomip %st(1), %st
    jbe .Lroot_pair_extended_clamp
    fsubl .Lroot_two63(%rip)
    fistpq 24(%rsp)
    movq 24(%rsp), %r8
    btcq $63, %r8
    jmp .Lroot_pair_extended_ready
.Lroot_pair_extended_clamp:
    fstp %st(0)
    movq $-1, %r8
.Lroot_pair_extended_ready:
    testl %r10d, %r10d
    jz .Lroot_pair_extended_preserved
    fldcw (%rsp)
.Lroot_pair_extended_preserved:
    addq $32, %rsp
    .cfi_adjust_cfa_offset -32
.Lroot_pair_square:
    movq %r8, %rax
    mulq %r8
    cmpq %rsi, %rdx
    ja .Lroot_pair_down
    jb .Lroot_pair_next
    cmpq %rdi, %rax
    ja .Lroot_pair_down
.Lroot_pair_next:
    cmpq $-1, %r8
    je .Lroot_pair_done
    leaq 1(%r8), %rax
    mulq %rax
    cmpq %rsi, %rdx
    ja .Lroot_pair_done
    jb .Lroot_pair_up
    cmpq %rdi, %rax
    ja .Lroot_pair_done
.Lroot_pair_up:
    incq %r8
    jmp .Lroot_pair_square
.Lroot_pair_down:
    decq %r8
    jmp .Lroot_pair_square
.Lroot_pair_max:
    movq $-1, %r8
.Lroot_pair_done:
    movq %r8, %rax
    ret
    .cfi_endproc
.size numz_isqrt_pair, .-numz_isqrt_pair

/* A normalised four-word source has high root s>=2^63. The quotient estimate's only possible
 * error is one unit, just as in the shared exact-root algorithm. Keep the high-root remainder
 * and quotient in registers; the floating caller separately proves its final rounding enclosure. */
.p2align 4
.hidden num_integer_sqrt_quad_estimate
.globl num_integer_sqrt_quad_estimate
.type num_integer_sqrt_quad_estimate, @function
num_integer_sqrt_quad_estimate:
    .cfi_startproc
    endbr64
    pushq %r12
    .cfi_adjust_cfa_offset 8
    .cfi_offset %r12, -16
    pushq %r13
    .cfi_adjust_cfa_offset 8
    .cfi_offset %r13, -24
    pushq %r14
    .cfi_adjust_cfa_offset 8
    .cfi_offset %r14, -32
    movq 8(%rdi), %r12
    movq 16(%rdi), %r13
    movq 24(%rdi), %r14
    movq %r13, %rdi
    movq %r14, %rsi
    call numz_isqrt_pair
    movq %rax, %r8
    mulq %rax
    subq %rax, %r13
    sbbq %rdx, %r14
    testq %r14, %r14
    jz .Lroot_quad_divide
    leaq (%r8,%r8), %r9
    cmpq %r9, %r13
    jae .Lroot_quad_clamp
.Lroot_quad_divide:
    movq %r12, %rax
    shrq $1, %rax
    movq %r13, %rcx
    shlq $63, %rcx
    orq %rcx, %rax
    movq %r13, %rdx
    shrdq $1, %r14, %rdx
    divq %r8
    jmp .Lroot_quad_ready
.Lroot_quad_clamp:
    movq $-1, %rax
.Lroot_quad_ready:
    movq %r8, %rdx
    popq %r14
    .cfi_restore %r14
    .cfi_adjust_cfa_offset -8
    popq %r13
    .cfi_restore %r13
    .cfi_adjust_cfa_offset -8
    popq %r12
    .cfi_restore %r12
    .cfi_adjust_cfa_offset -8
    ret
    .cfi_endproc
.size num_integer_sqrt_quad_estimate, .-num_integer_sqrt_quad_estimate

/* Let B=2^64, H=n3*B+n2, and s=floor(sqrt(H)). Extended fsqrt of n3*B is an
 * integer t with |t-sqrt(n3*B)|<1 in every rounding direction. The omitted n2
 * changes the root by less than one. Therefore a=t-1 is positive, a<=s, and
 * s-a<=2. With A=a*B and x=sqrt(N), floor(A+(N-A*A)/(2*A)) differs from x by
 * less than ten integer units: x-A<3*B and A>=(B/2-1)*B. Dropping n0 before
 * the quotient can lower its floor by at most one. Sixteen units enclose both
 * errors. The quotient's high word is at most three, obtained by subtraction;
 * only its low word needs DIV. Saturation near B^2 makes the enclosure narrower.
 * No exact high-root correction or optional instruction is needed. */
.p2align 4
.hidden num_integer_sqrt_quad_coarse
.globl num_integer_sqrt_quad_coarse
.type num_integer_sqrt_quad_coarse, @function
num_integer_sqrt_quad_coarse:
    .cfi_startproc
    endbr64
    movq 8(%rdi), %r9
    movq 16(%rdi), %rsi
    movq 24(%rdi), %rdx
    jmp .Lroot_prefix_ready
    .cfi_endproc
.size num_integer_sqrt_quad_coarse, .-num_integer_sqrt_quad_coarse

/* The three high words alone determine the same sixteen-unit enclosure; the low word is not sampled. */
.p2align 4
.hidden num_integer_sqrt_quad_prefix
.globl num_integer_sqrt_quad_prefix
.type num_integer_sqrt_quad_prefix, @function
num_integer_sqrt_quad_prefix:
    .cfi_startproc
    endbr64
    movq %rdi, %r9
.Lroot_prefix_ready:
    movq %rdx, %r11
    subq $32, %rsp
    .cfi_adjust_cfa_offset 32
    movq %r11, 8(%rsp)
    fnstcw (%rsp)
    movzwl (%rsp), %eax
    xorl %r10d, %r10d
    movl %eax, %ecx
    andl $0x300, %ecx
    cmpl $0x300, %ecx
    je .Lroot_coarse_seed
    incl %r10d
    orw $0x300, %ax
    movw %ax, 2(%rsp)
    fldcw 2(%rsp)
.Lroot_coarse_seed:
    fildq 8(%rsp)
    testq %r11, %r11
    jns .Lroot_coarse_unsigned
    faddl .Lroot_two64(%rip)
.Lroot_coarse_unsigned:
    fmull .Lroot_two64(%rip)
    fsqrt
    /* For n3<=B-2, sqrt(n3*B)<B-1, so even upward extended rounding stays below B.
     * Only n3=B-1 can round to B; its conservative seed is B-2 in every direction. */
    cmpq $-1, %r11
    je .Lroot_coarse_clamp
    fsubl .Lroot_two63(%rip)
    fistpq 24(%rsp)
    movq 24(%rsp), %r8
    btcq $63, %r8
    jmp .Lroot_coarse_restore
.Lroot_coarse_clamp:
    fstp %st(0)
    movq $-1, %r8
.Lroot_coarse_restore:
    testl %r10d, %r10d
    jz .Lroot_coarse_integer
    fldcw (%rsp)
.Lroot_coarse_integer:
    addq $32, %rsp
    .cfi_adjust_cfa_offset -32
    decq %r8
    movq %r8, %rax
    mulq %r8
    movq %r11, %rdi
    subq %rax, %rsi
    sbbq %rdx, %rdi
    movq %r9, %rax
    shrq $1, %rax
    movq %rsi, %rcx
    shlq $63, %rcx
    orq %rcx, %rax
    shrq $1, %rdi
    rcrq $1, %rsi
    xorl %r10d, %r10d
.Lroot_coarse_high:
    testq %rdi, %rdi
    jnz .Lroot_coarse_subtract
    cmpq %r8, %rsi
    jb .Lroot_coarse_divide
.Lroot_coarse_subtract:
    subq %r8, %rsi
    sbbq $0, %rdi
    incq %r10
    jmp .Lroot_coarse_high
.Lroot_coarse_divide:
    movq %rsi, %rdx
    divq %r8
    movq %r8, %rdx
    addq %r10, %rdx
    jc .Lroot_coarse_saturate
    ret
.Lroot_coarse_saturate:
    movq $-1, %rax
    movq %rax, %rdx
    ret
    .cfi_endproc
.size num_integer_sqrt_quad_prefix, .-num_integer_sqrt_quad_prefix

.section .rodata
.p2align 3
.Lroot_two63:
    .quad 0x43e0000000000000
.Lroot_two64:
    .quad 0x43f0000000000000
.section .note.GNU-stack,"",@progbits
