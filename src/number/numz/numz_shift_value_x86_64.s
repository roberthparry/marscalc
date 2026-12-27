/**
 * @file numz_shift_value_x86_64.s
 * @brief Complete native wide-result shift callbacks with existing integer ownership semantics.
 *
 * The concrete backend has already validated its heap operand; primitive
 * promotion supplies a validated non-zero native magnitude. Ordinary wide
 * results need one allocation and one packed metadata publication, with no
 * intermediate handle or repeated compaction. Scoped owners, reversed signed
 * distances and narrow results tail-call the owning C implementation before
 * changing output. Fixed offsets are asserted by numz.c; no layout is public.
 * Native promotions by fewer than 128 bits resolve their three/four result
 * words into bounded stack storage before allocating the one final owner.
 * They retain complete overflow, allocation-failure and temporary-scope policy.
 * Three- and four-word zero prefixes use two bounded SSE2 stores; their intentional overlap
 * stays entirely inside the prefix. Larger prefixes retain the streaming fill.
 */
.text
.hidden num_owned_allocate
.p2align 4
.globl numz_shift_left_value
.hidden numz_shift_left_value
.type numz_shift_left_value, @function
numz_shift_left_value:
    .cfi_startproc
    endbr64
    testq %rsi, %rsi
    js numz_shift_left_fallback
    movq num_scope_current@gottpoff(%rip), %rax
    cmpq $0, %fs:(%rax)
    jne numz_shift_left_fallback
    movq 8(%rsp), %rdx
    movq 16(%rdx), %rax
    cmpq $2, %rax
    jbe numz_shift_left_fallback
    movq %rsi, %r10
    shrq $6, %r10
    leaq 1(%rax,%r10), %r10
    movabsq $0x1ffffffffffffffb, %r11
    cmpq %r11, %r10
    ja numz_shift_left_fallback
    pushq %rbx
    .cfi_adjust_cfa_offset 8
    .cfi_offset %rbx, -16
    pushq %r12
    .cfi_adjust_cfa_offset 8
    .cfi_offset %r12, -24
    pushq %r13
    .cfi_adjust_cfa_offset 8
    .cfi_offset %r13, -32
    movq %rdi, %rbx
    movq %rdx, %r12
    movq %rsi, %r13
    leaq 32(,%r10,8), %rdi
    call num_owned_allocate
    testq %rax, %rax
    jz .Lowned_left_failed
    movq %r13, %r9
    shrq $6, %r9
    movq 16(%r12), %rdx
    leaq 1(%rdx,%r9), %r10
    movq 24(%r12), %r8
    shrq $62, %r8
    shlq $62, %r8
    orq %r10, %r8
    movq %r8, 24(%rax)
    decq %r10
    movq %r10, 16(%rax)
    movq $0, (%rax)
    leaq 32(%rax), %rdi
    movq %rdi, 8(%rax)
    movq %rax, %xmm0
    movups %xmm0, (%rbx)
    leaq number_numz_backend(%rip), %r8
    movq %r8, 16(%rbx)
    movq 8(%r12), %rsi
    movq %rax, %r12
    cmpq $2, %r9
    ja .Lowned_left_clear_many
    testq %r9, %r9
    jz .Lowned_left_prefix_ready
    movq $0, (%rdi)
    addq $8, %rdi
    cmpq $2, %r9
    jne .Lowned_left_prefix_ready
    movq $0, (%rdi)
    addq $8, %rdi
    jmp .Lowned_left_prefix_ready
.Lowned_left_clear_many:
    cmpq $4, %r9
    ja .Lowned_left_clear_stream
    pxor %xmm0, %xmm0
    movups %xmm0, (%rdi)
    movups %xmm0, -16(%rdi,%r9,8)
    leaq (%rdi,%r9,8), %rdi
    jmp .Lowned_left_prefix_ready
.Lowned_left_clear_stream:
    movq %r9, %rcx
    xorl %eax, %eax
    rep stosq
.Lowned_left_prefix_ready:
    movl %r13d, %ecx
    andl $63, %ecx
    jz .Lowned_left_copy
    call num_integer_shift_left_carry
    /* The word kernel already computed the displaced high bits exactly. */
    testq %rax, %rax
    jz .Lowned_left_return
    movq 16(%r12), %rcx
    movq 8(%r12), %rdx
    movq %rax, (%rdx,%rcx,8)
    incq 16(%r12)
    jmp .Lowned_left_return
.Lowned_left_copy:
    call numz_words_copy
.Lowned_left_return:
    .cfi_remember_state
    movq %rbx, %rax
    popq %r13
    .cfi_adjust_cfa_offset -8
    .cfi_restore %r13
    popq %r12
    .cfi_adjust_cfa_offset -8
    .cfi_restore %r12
    popq %rbx
    .cfi_adjust_cfa_offset -8
    .cfi_restore %rbx
    ret
    .cfi_restore_state
.Lowned_left_failed:
    pxor %xmm0, %xmm0
    movups %xmm0, (%rbx)
    movq $0, 16(%rbx)
    jmp .Lowned_left_return
    .cfi_endproc
.size numz_shift_left_value, .-numz_shift_left_value

.p2align 4
.globl numz_shift_right_value
.hidden numz_shift_right_value
.type numz_shift_right_value, @function
numz_shift_right_value:
    .cfi_startproc
    endbr64
    testq %rsi, %rsi
    js numz_shift_right_fallback
    movq num_scope_current@gottpoff(%rip), %rax
    cmpq $0, %fs:(%rax)
    jne numz_shift_right_fallback
    movq 8(%rsp), %rdx
    testb $128, 31(%rdx)
    jnz numz_shift_right_fallback
    movq %rsi, %r8
    shrq $6, %r8
    movq 16(%rdx), %r9
    cmpq %r9, %r8
    jae numz_shift_right_fallback
    subq %r8, %r9
    cmpq $3, %r9
    jb numz_shift_right_fallback
    /* Prove the normalised length from the source before allocation and shifting. */
    movl %esi, %ecx
    movq 8(%rdx), %rax
    movq 16(%rdx), %r10
    movq -8(%rax,%r10,8), %rax
    shrq %cl, %rax
    movq %r9, %r11
    cmpq $1, %rax
    sbbq $0, %r11
    cmpq $3, %r11
    jb numz_shift_right_fallback
    /* The unpublished result slot can hold this proof until its final tag is written. */
    movq %r11, 16(%rdi)
.Lowned_right_frame:
    pushq %rbx
    .cfi_adjust_cfa_offset 8
    .cfi_offset %rbx, -16
    pushq %r12
    .cfi_adjust_cfa_offset 8
    .cfi_offset %r12, -24
    pushq %r13
    .cfi_adjust_cfa_offset 8
    .cfi_offset %r13, -32
    movq %rdi, %rbx
    movq 8(%rdx), %r12
    leaq (%r12,%r8,8), %r12
    movq %r9, %r13
    movq %rsi, (%rbx)
    leaq 32(,%r9,8), %rdi
    call num_owned_allocate
    testq %rax, %rax
    jz .Lowned_right_failed
    movq (%rbx), %rcx
    movq %r13, %rdx
    movq $0, (%rax)
    leaq 32(%rax), %rdi
    movq %rdi, 8(%rax)
    movq 16(%rbx), %r10
    movq %r10, 16(%rax)
    movabsq $0x4000000000000000, %r9
    orq %rdx, %r9
    movq %r9, 24(%rax)
    movq %rax, %xmm0
    movups %xmm0, (%rbx)
    leaq number_numz_backend(%rip), %r9
    movq %r9, 16(%rbx)
    movq %r12, %rsi
    andl $63, %ecx
    jz .Lowned_right_copy
    call num_integer_shift_right_span
    jmp .Lowned_right_return
.Lowned_right_copy:
    call numz_words_copy
.Lowned_right_return:
    .cfi_remember_state
    movq %rbx, %rax
    popq %r13
    .cfi_adjust_cfa_offset -8
    .cfi_restore %r13
    popq %r12
    .cfi_adjust_cfa_offset -8
    .cfi_restore %r12
    popq %rbx
    .cfi_adjust_cfa_offset -8
    .cfi_restore %rbx
    ret
    .cfi_restore_state
.Lowned_right_failed:
    pxor %xmm0, %xmm0
    movups %xmm0, (%rbx)
    movq $0, 16(%rbx)
    jmp .Lowned_right_return
    .cfi_endproc
.size numz_shift_right_value, .-numz_shift_right_value

/* The primitive dispatcher has proved that the shifted magnitude needs a heap owner. */
.p2align 4
.globl numz_shift_promoted
.hidden numz_shift_promoted
.type numz_shift_promoted, @function
numz_shift_promoted:
    .cfi_startproc
    endbr64
    movq num_scope_current@gottpoff(%rip), %rax
    cmpq $0, %fs:(%rax)
    jne numz_shift_promoted_fallback
    cmpq $128, %rcx
    jb .Lpromoted_bounded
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
    subq $24, %rsp
    .cfi_adjust_cfa_offset 24
    movq %rdi, %rbx
    movq %rsi, %r12
    movq %rdx, %r13
    movzbl %r8b, %ebp
    movq %rcx, %r15
    shrq $6, %r15
    andl $63, %ecx
    movl %ecx, (%rsp)
    movl $1, %r14d
    movq %r12, %rax
    testq %r13, %r13
    jz .Lpromoted_top
    movl $2, %r14d
    movq %r13, %rax
.Lpromoted_top:
    testl %ecx, %ecx
    jz .Lpromoted_no_carry
    negl %ecx
    shrq %cl, %rax
    jmp .Lpromoted_carry_ready
.Lpromoted_no_carry:
    xorl %eax, %eax
.Lpromoted_carry_ready:
    movq %rax, 8(%rsp)
    addq %r15, %r14
    cmpq $1, %rax
    sbbq $-1, %r14
    movabsq $0x1ffffffffffffffb, %rax
    cmpq %rax, %r14
    ja .Lpromoted_overflow
    leaq 32(,%r14,8), %rdi
    call num_owned_allocate
    testq %rax, %rax
    jz .Lpromoted_failed
    movq %rax, (%rbx)
    movq $0, 8(%rbx)
    leaq number_numz_backend(%rip), %rdx
    movq %rdx, 16(%rbx)
    movq $0, (%rax)
    leaq 32(%rax), %rdi
    movq %rdi, 8(%rax)
    movq %r14, 16(%rax)
    negq %rbp
    orq $1, %rbp
    shlq $62, %rbp
    orq %r14, %rbp
    movq %rbp, 24(%rax)
    cmpq $2, %r15
    ja .Lpromoted_clear_many
    testq %r15, %r15
    jz .Lpromoted_prefix_ready
    movq $0, (%rdi)
    addq $8, %rdi
    cmpq $2, %r15
    jne .Lpromoted_prefix_ready
    movq $0, (%rdi)
    addq $8, %rdi
    jmp .Lpromoted_prefix_ready
.Lpromoted_clear_many:
    cmpq $4, %r15
    ja .Lpromoted_clear_stream
    pxor %xmm0, %xmm0
    movups %xmm0, (%rdi)
    movups %xmm0, -16(%rdi,%r15,8)
    leaq (%rdi,%r15,8), %rdi
    jmp .Lpromoted_prefix_ready
.Lpromoted_clear_stream:
    movq %r15, %rcx
    xorl %eax, %eax
    rep stosq
.Lpromoted_prefix_ready:
    movl (%rsp), %ecx
    testq %r13, %r13
    jz .Lpromoted_low
    shldq %cl, %r12, %r13
    movq %r13, 8(%rdi)
.Lpromoted_low:
    shlq %cl, %r12
    movq %r12, (%rdi)
    movq 8(%rsp), %rdx
    testq %rdx, %rdx
    jz .Lpromoted_return
    movq (%rbx), %rax
    movq 8(%rax), %rax
    movq %rdx, -8(%rax,%r14,8)
.Lpromoted_return:
    .cfi_remember_state
    movq %rbx, %rax
    addq $24, %rsp
    .cfi_adjust_cfa_offset -24
    popq %r15
    .cfi_adjust_cfa_offset -8
    .cfi_restore %r15
    popq %r14
    .cfi_adjust_cfa_offset -8
    .cfi_restore %r14
    popq %r13
    .cfi_adjust_cfa_offset -8
    .cfi_restore %r13
    popq %r12
    .cfi_adjust_cfa_offset -8
    .cfi_restore %r12
    popq %rbp
    .cfi_adjust_cfa_offset -8
    .cfi_restore %rbp
    popq %rbx
    .cfi_adjust_cfa_offset -8
    .cfi_restore %rbx
    ret
    .cfi_restore_state
.Lpromoted_overflow:
    call __errno_location@PLT
    movl $75, (%rax)
.Lpromoted_failed:
    pxor %xmm0, %xmm0
    movups %xmm0, (%rbx)
    movq $0, 16(%rbx)
    jmp .Lpromoted_return
    .cfi_endproc
.size numz_shift_promoted, .-numz_shift_promoted

/* Bounded native shifts capture all digits before allocation, preserving only the independent result slot. */
.p2align 4
.type .Lpromoted_bounded, @function
.Lpromoted_bounded:
    .cfi_startproc
    pushq %rbx
    .cfi_adjust_cfa_offset 8
    .cfi_offset %rbx, -16
    movq %rdi, %rbx
    subq $48, %rsp
    .cfi_adjust_cfa_offset 48
    cmpq $64, %rcx
    jae .Lpromoted_bounded_whole
    /* Overflow was proved by the caller, so this partial shift has a non-zero third word. */
    movq %rdx, %r11
    negl %ecx
    shrq %cl, %r11
    negl %ecx
    shldq %cl, %rsi, %rdx
    shlq %cl, %rsi
    movq %rsi, (%rsp)
    movq %rdx, 8(%rsp)
    movq %r11, 16(%rsp)
    movl $3, %edx
    jmp .Lpromoted_bounded_capture
.Lpromoted_bounded_whole:
    andl $63, %ecx
    xorl %r11d, %r11d
    testl %ecx, %ecx
    jz .Lpromoted_bounded_digits
    movq %rdx, %r11
    negl %ecx
    shrq %cl, %r11
    negl %ecx
    shldq %cl, %rsi, %rdx
    shlq %cl, %rsi
.Lpromoted_bounded_digits:
    movq $0, (%rsp)
    movq %rsi, 8(%rsp)
    movq %rdx, 16(%rsp)
    movq %r11, 24(%rsp)
    movl $3, %edx
    cmpq $1, %r11
    sbbq $-1, %rdx
.Lpromoted_bounded_capture:
    movzbl %r8b, %r8d
    leal 1(%r8,%r8), %r8d
    shlq $62, %r8
    orq %rdx, %r8
    movq %r8, 32(%rsp)
    leaq 32(,%rdx,8), %rdi
    call num_owned_allocate
    testq %rax, %rax
    jz .Lpromoted_bounded_failed
    movq 32(%rsp), %r8
    movq %r8, %rdx
    shlq $2, %rdx
    shrq $2, %rdx
    movq $0, (%rax)
    leaq 32(%rax), %rcx
    movq %rcx, 8(%rax)
    movq %rdx, 16(%rax)
    movq %r8, 24(%rax)
    movdqu (%rsp), %xmm0
    movups %xmm0, 32(%rax)
    movq 16(%rsp), %rcx
    movq %rcx, 48(%rax)
    cmpq $4, %rdx
    jne .Lpromoted_bounded_publish
    movq 24(%rsp), %rcx
    movq %rcx, 56(%rax)
.Lpromoted_bounded_publish:
    movq %rax, %xmm0
    movups %xmm0, (%rbx)
    leaq number_numz_backend(%rip), %rcx
    movq %rcx, 16(%rbx)
.Lpromoted_bounded_return:
    .cfi_remember_state
    movq %rbx, %rax
    addq $48, %rsp
    .cfi_adjust_cfa_offset -48
    popq %rbx
    .cfi_adjust_cfa_offset -8
    .cfi_restore %rbx
    ret
    .cfi_restore_state
.Lpromoted_bounded_failed:
    pxor %xmm0, %xmm0
    movups %xmm0, (%rbx)
    movq $0, 16(%rbx)
    jmp .Lpromoted_bounded_return
    .cfi_endproc
.size .Lpromoted_bounded, .-.Lpromoted_bounded
.section .note.GNU-stack,"",@progbits
