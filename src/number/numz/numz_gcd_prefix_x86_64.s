/**
 * @file numz_gcd_prefix_x86_64.s
 * @brief Complete baseline x86-64 kernel for bounded two-word Euclidean batches.
 *
 * Positive inverse columns remain in registers. Quotient-one steps need two
 * coefficient additions; other quotients use one native divide with exact
 * product correction. Keeping both remainders and their gap above 2^65 bounds
 * every coefficient below 2^63 for 128-bit input prefixes. No calls, macros,
 * optional instruction sets, allocations or retained state are involved.
 * SysV arguments are the hidden output pointer, left low/high, right low/high.
 */
.text
.p2align 4
.globl numz_gcd_prefix_matrix
.type numz_gcd_prefix_matrix, @function
numz_gcd_prefix_matrix:
    .cfi_startproc
    endbr64
    cmpq $2, %rdx
    jb .Lprefix_identity
    cmpq $2, %r8
    jb .Lprefix_identity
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
    movq %rdx, %r15
    movq %rcx, %rbx
    movl $1, %r9d
    xorl %r10d, %r10d
    xorl %r11d, %r11d
    movl $1, %r12d
    movq %rdi, -8(%rsp)
    xorl %edi, %edi
    cmpq %rbx, %rsi
    movq %r15, %rax
    sbbq %r8, %rax
    jb .Lprefix_reduce_y

.p2align 4
.Lprefix_reduce_x:
    movq %r15, %rax
    orq %r8, %rax
    shrq $32, %rax
    jz .Lprefix_scalar
    movq %rsi, %r13
    movq %r15, %r14
    subq %rbx, %r13
    sbbq %r8, %r14
    cmpq %rbx, %r13
    movq %r14, %rax
    sbbq %r8, %rax
    jae .Lprefix_quotient_x
    cmpq $2, %r14
    jb .Lprefix_done_x
    movq %rbx, %rax
    movq %r8, %rbp
    subq %r13, %rax
    sbbq %r14, %rbp
    cmpq $2, %rbp
    jb .Lprefix_done_x
    addq %r9, %r10
    addq %r11, %r12
    incq %rdi
    movq %r13, %rsi
    movq %r14, %r15

.Lprefix_reduce_y:
    movq %rbx, %r13
    movq %r8, %r14
    subq %rsi, %r13
    sbbq %r15, %r14
    cmpq %rsi, %r13
    movq %r14, %rax
    sbbq %r15, %rax
    jae .Lprefix_quotient_y
    cmpq $2, %r14
    jb .Lprefix_done_y
    movq %rsi, %rax
    movq %r15, %rbp
    subq %r13, %rax
    sbbq %r14, %rbp
    cmpq $2, %rbp
    jb .Lprefix_done_y
    addq %r10, %r9
    addq %r12, %r11
    incq %rdi
    movq %r13, %rbx
    movq %r14, %r8
    cmpq $4, %rdi
    jge .Lprefix_eight_ones
    jmp .Lprefix_reduce_x

.p2align 4
.Lprefix_quotient_x:
    xorl %edi, %edi
    subq %rbx, %r13
    sbbq %r8, %r14
    movl $2, %ecx
    cmpq %rbx, %r13
    movq %r14, %rax
    sbbq %r8, %rax
    jb .Lprefix_verify_x
    subq %rbx, %r13
    sbbq %r8, %r14
    movl $3, %ecx
    cmpq %rbx, %r13
    movq %r14, %rax
    sbbq %r8, %rax
    jb .Lprefix_verify_x
    bsrq %r15, %rcx
    incq %rcx
    cmpq $64, %rcx
    je .Lprefix_full_x
    movq %rsi, %rax
    movq %rbx, %rbp
    shrdq %cl, %r15, %rax
    shrdq %cl, %r8, %rbp
    testq %rbp, %rbp
    jz .Lprefix_done_x
    xorl %edx, %edx
    divq %rbp
    movq %rax, %rcx
    movq %rbx, %rax
    mulq %rcx
    movq %r8, %rbp
    imulq %rcx, %rbp
    addq %rdx, %rbp
    movq %rsi, %r13
    movq %r15, %r14
    subq %rax, %r13
    sbbq %rbp, %r14
    jnc .Lprefix_correct_x_up
.Lprefix_correct_x_down:
    decq %rcx
    addq %rbx, %r13
    adcq %r8, %r14
    jmp .Lprefix_verify_x
.Lprefix_correct_x_up:
    cmpq %rbx, %r13
    movq %r14, %rax
    sbbq %r8, %rax
    jb .Lprefix_verify_x
    incq %rcx
    subq %rbx, %r13
    sbbq %r8, %r14
.Lprefix_verify_x:
    cmpq %rbx, %r13
    movq %r14, %rax
    sbbq %r8, %rax
    jae .Lprefix_done_x
    cmpq $2, %r14
    jb .Lprefix_done_x
    movq %rbx, %rax
    movq %r8, %rbp
    subq %r13, %rax
    sbbq %r14, %rbp
    cmpq $2, %rbp
    jb .Lprefix_done_x
    movq %r9, %rax
    imulq %rcx, %rax
    addq %rax, %r10
    movq %r11, %rax
    imulq %rcx, %rax
    addq %rax, %r12
    movq %r13, %rsi
    movq %r14, %r15
    jmp .Lprefix_reduce_y

.p2align 4
.Lprefix_quotient_y:
    xorl %edi, %edi
    subq %rsi, %r13
    sbbq %r15, %r14
    movl $2, %ecx
    cmpq %rsi, %r13
    movq %r14, %rax
    sbbq %r15, %rax
    jb .Lprefix_verify_y
    subq %rsi, %r13
    sbbq %r15, %r14
    movl $3, %ecx
    cmpq %rsi, %r13
    movq %r14, %rax
    sbbq %r15, %rax
    jb .Lprefix_verify_y
    bsrq %r8, %rcx
    incq %rcx
    cmpq $64, %rcx
    je .Lprefix_full_y
    movq %rbx, %rax
    movq %rsi, %rbp
    shrdq %cl, %r8, %rax
    shrdq %cl, %r15, %rbp
    testq %rbp, %rbp
    jz .Lprefix_done_y
    xorl %edx, %edx
    divq %rbp
    movq %rax, %rcx
    movq %rsi, %rax
    mulq %rcx
    movq %r15, %rbp
    imulq %rcx, %rbp
    addq %rdx, %rbp
    movq %rbx, %r13
    movq %r8, %r14
    subq %rax, %r13
    sbbq %rbp, %r14
    jnc .Lprefix_correct_y_up
.Lprefix_correct_y_down:
    decq %rcx
    addq %rsi, %r13
    adcq %r15, %r14
    jmp .Lprefix_verify_y
.Lprefix_correct_y_up:
    cmpq %rsi, %r13
    movq %r14, %rax
    sbbq %r15, %rax
    jb .Lprefix_verify_y
    incq %rcx
    subq %rsi, %r13
    sbbq %r15, %r14
.Lprefix_verify_y:
    cmpq %rsi, %r13
    movq %r14, %rax
    sbbq %r15, %rax
    jae .Lprefix_done_y
    cmpq $2, %r14
    jb .Lprefix_done_y
    movq %rsi, %rax
    movq %r15, %rbp
    subq %r13, %rax
    sbbq %r14, %rbp
    cmpq $2, %rbp
    jb .Lprefix_done_y
    movq %r10, %rax
    imulq %rcx, %rax
    addq %rax, %r9
    movq %r12, %rax
    imulq %rcx, %rax
    addq %rax, %r11
    movq %r13, %rbx
    movq %r14, %r8
    jmp .Lprefix_reduce_x

/* Eight exact quotient-one steps are accepted together only when every
 * subtraction and the complete final bounds succeed. Inputs remain untouched
 * on rejection. This recognises a quotient run, not any particular values. */
.p2align 4
.Lprefix_eight_ones:
    movq %r15, %rax
    orq %r8, %rax
    shrq $32, %rax
    jz .Lprefix_scalar
    movq %rsi, %r13
    movq %r15, %r14
    movq %rbx, %rax
    movq %r8, %rdx
    subq %rax, %r13
    sbbq %rdx, %r14
    jc .Lprefix_ones_failed
    subq %r13, %rax
    sbbq %r14, %rdx
    jc .Lprefix_ones_failed
    subq %rax, %r13
    sbbq %rdx, %r14
    jc .Lprefix_ones_failed
    subq %r13, %rax
    sbbq %r14, %rdx
    jc .Lprefix_ones_failed
    subq %rax, %r13
    sbbq %rdx, %r14
    jc .Lprefix_ones_failed
    subq %r13, %rax
    sbbq %r14, %rdx
    jc .Lprefix_ones_failed
    subq %rax, %r13
    sbbq %rdx, %r14
    jc .Lprefix_ones_failed
    subq %r13, %rax
    sbbq %r14, %rdx
    jc .Lprefix_ones_failed
    cmpq $2, %rdx
    jb .Lprefix_ones_failed
    movq %r13, %rbp
    movq %r14, %rcx
    subq %rax, %rbp
    sbbq %rdx, %rcx
    jc .Lprefix_ones_failed
    cmpq $2, %rcx
    jb .Lprefix_ones_failed
    movq %r13, %rsi
    movq %r14, %r15
    movq %rax, %rbx
    movq %rdx, %r8
    addq %r9, %r10
    addq %r11, %r12
    addq %r10, %r9
    addq %r12, %r11
    addq %r9, %r10
    addq %r11, %r12
    addq %r10, %r9
    addq %r12, %r11
    addq %r9, %r10
    addq %r11, %r12
    addq %r10, %r9
    addq %r12, %r11
    addq %r9, %r10
    addq %r11, %r12
    addq %r10, %r9
    addq %r12, %r11
    jmp .Lprefix_eight_ones
.Lprefix_ones_failed:
    /* A failed run is finished one step at a time; do not retry overlapping
     * batches at its shrinking tail. A later non-unit quotient resets this. */
    movq $-4096, %rdi
    jmp .Lprefix_reduce_x

/* Discard 32 bits only after both operands fit 96 bits. Scalar remainders and
 * their gap stay at least 2^33. New local coefficients are below 2^31; together
 * with the original prefix error, each transformed error is below 2^32. The
 * positive complete inverse coefficients remain below 2^63 by the unchanged
 * input = inverse * remainder identity. */
.Lprefix_scalar:
    xorl %edi, %edi
    shrdq $32, %r15, %rsi
    shrdq $32, %r8, %rbx
    movabsq $8589934592, %r8
    cmpq %rbx, %rsi
    jb .Lprefix_scalar_y
.p2align 4
.Lprefix_scalar_x:
    movq %rsi, %r13
    subq %rbx, %r13
    cmpq %rbx, %r13
    jae .Lprefix_scalar_qx
    cmpq %r8, %r13
    jb .Lprefix_done_x
    movq %rbx, %rax
    subq %r13, %rax
    cmpq %r8, %rax
    jb .Lprefix_done_x
    addq %r9, %r10
    addq %r11, %r12
    movq %r13, %rsi
    incq %rdi
.Lprefix_scalar_y:
    movq %rbx, %r13
    subq %rsi, %r13
    cmpq %rsi, %r13
    jae .Lprefix_scalar_qy
    cmpq %r8, %r13
    jb .Lprefix_done_y
    movq %rsi, %rax
    subq %r13, %rax
    cmpq %r8, %rax
    jb .Lprefix_done_y
    addq %r10, %r9
    addq %r12, %r11
    movq %r13, %rbx
    incq %rdi
    cmpq $4, %rdi
    jge .Lprefix_scalar_ones
    jmp .Lprefix_scalar_x
.Lprefix_scalar_qx:
    xorl %edi, %edi
    subq %rbx, %r13
    movl $2, %ecx
    cmpq %rbx, %r13
    jb .Lprefix_scalar_vx
    subq %rbx, %r13
    movl $3, %ecx
    cmpq %rbx, %r13
    jb .Lprefix_scalar_vx
    movq %rsi, %rax
    xorl %edx, %edx
    divq %rbx
    movq %rax, %rcx
    movq %rdx, %r13
.Lprefix_scalar_vx:
    cmpq %r8, %r13
    jb .Lprefix_done_x
    movq %rbx, %rax
    subq %r13, %rax
    cmpq %r8, %rax
    jb .Lprefix_done_x
    movq %r9, %rax
    imulq %rcx, %rax
    addq %rax, %r10
    movq %r11, %rax
    imulq %rcx, %rax
    addq %rax, %r12
    movq %r13, %rsi
    jmp .Lprefix_scalar_y
.Lprefix_scalar_qy:
    xorl %edi, %edi
    subq %rsi, %r13
    movl $2, %ecx
    cmpq %rsi, %r13
    jb .Lprefix_scalar_vy
    subq %rsi, %r13
    movl $3, %ecx
    cmpq %rsi, %r13
    jb .Lprefix_scalar_vy
    movq %rbx, %rax
    xorl %edx, %edx
    divq %rsi
    movq %rax, %rcx
    movq %rdx, %r13
.Lprefix_scalar_vy:
    cmpq %r8, %r13
    jb .Lprefix_done_y
    movq %rsi, %rax
    subq %r13, %rax
    cmpq %r8, %rax
    jb .Lprefix_done_y
    movq %r10, %rax
    imulq %rcx, %rax
    addq %rax, %r9
    movq %r12, %rax
    imulq %rcx, %rax
    addq %rax, %r11
    movq %r13, %rbx
    jmp .Lprefix_scalar_x

/* Eight unit quotients use scalar subtraction while retaining full coefficient precision. */
.Lprefix_scalar_ones:
    movq %rsi, %r13
    movq %rbx, %rax
    subq %rax, %r13
    jc .Lprefix_scalar_ones_failed
    subq %r13, %rax
    jc .Lprefix_scalar_ones_failed
    subq %rax, %r13
    jc .Lprefix_scalar_ones_failed
    subq %r13, %rax
    jc .Lprefix_scalar_ones_failed
    subq %rax, %r13
    jc .Lprefix_scalar_ones_failed
    subq %r13, %rax
    jc .Lprefix_scalar_ones_failed
    subq %rax, %r13
    jc .Lprefix_scalar_ones_failed
    subq %r13, %rax
    jc .Lprefix_scalar_ones_failed
    cmpq %r8, %rax
    jb .Lprefix_scalar_ones_failed
    movq %r13, %rdx
    subq %rax, %rdx
    jc .Lprefix_scalar_ones_failed
    cmpq %r8, %rdx
    jb .Lprefix_scalar_ones_failed
    movq %r13, %rsi
    movq %rax, %rbx
    addq %r9, %r10
    addq %r11, %r12
    addq %r10, %r9
    addq %r12, %r11
    addq %r9, %r10
    addq %r11, %r12
    addq %r10, %r9
    addq %r12, %r11
    addq %r9, %r10
    addq %r11, %r12
    addq %r10, %r9
    addq %r12, %r11
    addq %r9, %r10
    addq %r11, %r12
    addq %r10, %r9
    addq %r12, %r11
    jmp .Lprefix_scalar_ones
.Lprefix_scalar_ones_failed:
    movq $-4096, %rdi
    jmp .Lprefix_scalar_x

/* Full-width estimates require the third product word to be checked explicitly. */
.Lprefix_full_x:
    movq %r15, %rax
    xorl %edx, %edx
    divq %r8
    movq %rax, %rcx
    movq %rbx, %rax
    mulq %rcx
    movq %rax, %r13
    movq %rdx, %r14
    movq %r8, %rax
    mulq %rcx
    testq %rdx, %rdx
    jnz .Lprefix_done_x
    addq %rax, %r14
    jc .Lprefix_done_x
    movq %rsi, %rax
    movq %r15, %rbp
    subq %r13, %rax
    sbbq %r14, %rbp
    movq %rax, %r13
    movq %rbp, %r14
    jc .Lprefix_correct_x_down
    jmp .Lprefix_correct_x_up

.Lprefix_full_y:
    movq %r8, %rax
    xorl %edx, %edx
    divq %r15
    movq %rax, %rcx
    movq %rsi, %rax
    mulq %rcx
    movq %rax, %r13
    movq %rdx, %r14
    movq %r15, %rax
    mulq %rcx
    testq %rdx, %rdx
    jnz .Lprefix_done_y
    addq %rax, %r14
    jc .Lprefix_done_y
    movq %rbx, %rax
    movq %r8, %rbp
    subq %r13, %rax
    sbbq %r14, %rbp
    movq %rax, %r13
    movq %rbp, %r14
    jc .Lprefix_correct_y_down
    jmp .Lprefix_correct_y_up

.Lprefix_done_x:
    movq -8(%rsp), %rdi
    movq %r12, 0(%rdi)
    negq %r10
    negq %r11
    movq %r10, 8(%rdi)
    movq %r11, 16(%rdi)
    movq %r9, 24(%rdi)
    jmp .Lprefix_return
.Lprefix_done_y:
    movq -8(%rsp), %rdi
    negq %r11
    negq %r10
    movq %r11, 0(%rdi)
    movq %r9, 8(%rdi)
    movq %r12, 16(%rdi)
    movq %r10, 24(%rdi)
.Lprefix_return:
    movq %rdi, %rax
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
.Lprefix_identity:
    movq $1, 0(%rdi)
    movq $0, 8(%rdi)
    movq $0, 16(%rdi)
    movq $1, 24(%rdi)
    movq %rdi, %rax
    ret
    .cfi_endproc
.size numz_gcd_prefix_matrix, .-numz_gcd_prefix_matrix
.section .note.GNU-stack,"",@progbits
