/*
 * @file number_division_x86_64.s
 * @brief Complete SysV owning division for fresh bounded destinations.
 *
 * Canonical heap inputs, a normalised divisor and a proved wide quotient permit direct
 * independent output allocation. Other inputs and temporary scopes retain the C entry.
 * The quotient kernel is shared; only construction and publication use this complete frame.
 * The general allocation classes hold the small quotient while the adjacent-storage slot
 * reuses the larger remainder span. No live result shares ownership or storage with another.
 * Integer layout and rounding-policy assertions belong to numz.c and number_division.c.
 */
.text
.p2align 4
.hidden num_divmod_round_fallback
.globl num_divmod_round
.type num_divmod_round, @function
num_divmod_round:
    .cfi_startproc
    endbr64
    cmpl $2, %edi
    ja .Lowning_divmod_general
    testq %rsi, %rsi
    jz .Lowning_divmod_general
    testq %rdx, %rdx
    jz .Lowning_divmod_general
    cmpq %rsi, %rdx
    je .Lowning_divmod_general
    cmpq $0, 16(%rsi)
    jne .Lowning_divmod_general
    cmpq $0, 16(%rdx)
    jne .Lowning_divmod_general
    leaq number_numz_backend(%rip), %rax
    cmpq %rax, 24(%rsp)
    jne .Lowning_divmod_general
    cmpq %rax, 48(%rsp)
    jne .Lowning_divmod_general
    movq num_scope_current@gottpoff(%rip), %rax
    cmpq $0, %fs:(%rax)
    jne .Lowning_divmod_general
    movq 8(%rsp), %rcx
    movq 32(%rsp), %r8
    movq 16(%rcx), %r9
    movq 16(%r8), %r10
    cmpq $32, %r9
    ja .Lowning_divmod_general
    cmpq $3, %r10
    jb .Lowning_divmod_general
    leaq 3(%r10), %r11
    cmpq %r11, %r9
    jb .Lowning_divmod_general
    movq 8(%r8), %rax
    cmpq $0, -8(%rax,%r10,8)
    jns .Lowning_divmod_general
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
    subq $88, %rsp
    .cfi_adjust_cfa_offset 88
    movq %rsi, %rbx
    movq %rdx, %rbp
    movq %r9, %r14
    movq %r10, %r15
    movl %edi, 48(%rsp)
    movq 8(%rcx), %rsi
    movq %rsi, 0(%rsp)
    movq %rax, 8(%rsp)
    movq 24(%rcx), %rax
    shrq $63, %rax
    movq 24(%r8), %rdx
    shrq $63, %rdx
    leaq (%rax,%rax), %rcx
    xorq %rdx, %rax
    orq %rcx, %rax
    leaq (%rax,%rdx,4), %rax
    movq %rax, 40(%rsp)
    movq %r14, %r12
    subq %r15, %r12
    incq %r12
    movq %r12, 16(%rsp)
    leaq 32(,%r12,8), %rdi
    /* Keep the larger reusable remainder span available for its own allocation. */
    call num_owned_allocate
    testq %rax, %rax
    jz .Lowning_divmod_failed
    movq %rax, %r13
    movq %rax, 24(%rsp)
    movq $0, (%rax)
    leaq 32(%rax), %rdx
    movq %rdx, 8(%rax)
    movq %r12, 16(%rax)
    movq %r12, %rcx
    btsq $62, %rcx
    testb $1, 40(%rsp)
    jz .Lowning_divmod_quotient_sign
    btsq $63, %rcx
.Lowning_divmod_quotient_sign:
    movq %rcx, 24(%rax)
    leaq 40(,%r14,8), %rdi
    call numz_adjacent_allocate
    testq %rax, %rax
    jz .Lowning_divmod_failed_second
    movq %rax, 32(%rsp)
    movq $0, (%rax)
    leaq 32(%rax), %rdi
    movq %rdi, 8(%rax)
    movq $0, 16(%rax)
    leaq 1(%r14), %rcx
    movq %rcx, 24(%rax)
    movq 0(%rsp), %rsi
    leaq (,%r14,8), %rdx
    call memcpy
    movq 32(%rsp), %rax
    movq 8(%rax), %rsi
    movq $0, (%rsi,%r14,8)
    movq 8(%r13), %rdi
    movq %r14, %rdx
    movq 8(%rsp), %rcx
    movq %r15, %r8
    call numz_divide_normalised
    movq 8(%r13), %rax
    cmpq $0, -8(%rax,%r12,8)
    sete %al
    movzbl %al, %eax
    subq %rax, %r12
    movq %r12, 16(%r13)
    movq 32(%rsp), %rax
    movq 8(%rax), %rsi
    movq %r15, %r12
.Lowning_divmod_remainder_count:
    cmpq $0, -8(%rsi,%r12,8)
    jne .Lowning_divmod_round
    decq %r12
    jnz .Lowning_divmod_remainder_count
    jmp .Lowning_divmod_publish
.Lowning_divmod_round:
    movl 48(%rsp), %eax
    testl %eax, %eax
    jz .Lowning_divmod_publish
    andl $1, %eax
    /* Only the quotient sign is relevant to the rounding decision. */
    movzbl 40(%rsp), %edx
    andl $1, %edx
    cmpl %edx, %eax
    jne .Lowning_divmod_publish
    movq 8(%r13), %rdi
    movq %rdi, %rsi
    movq 16(%r13), %rdx
    call numz_words_increment
    movq %rax, 16(%r13)
    movq 32(%rsp), %rax
    movq 8(%rax), %rdi
    movq 8(%rsp), %rsi
    movq %rdi, %rdx
    movq %r15, %rcx
    movq %r12, %r8
    call numz_words_sub_magnitude
    movq %rax, %r12
    movzbl 40(%rsp), %edx
    shrl $2, %edx
    cmpl $2, 48(%rsp)
    sete %al
    movzbl %al, %eax
    xorl %edx, %eax
    addl %eax, %eax
    movl %eax, 40(%rsp)
.Lowning_divmod_publish:
    movq 32(%rsp), %rsi
    movq %r12, 16(%rsi)
    leaq 1(%r14), %rax
    testq %r12, %r12
    jz .Lowning_divmod_remainder_sign
    btsq $62, %rax
    testb $2, 40(%rsp)
    jz .Lowning_divmod_remainder_sign
    btsq $63, %rax
.Lowning_divmod_remainder_sign:
    movq %rax, 24(%rsi)
    movq %r13, %xmm0
    movups %xmm0, (%rbx)
    leaq number_numz_backend(%rip), %rax
    movq %rax, 16(%rbx)
    cmpq $2, %r12
    jbe .Lowning_divmod_compact_remainder
    movq %rsi, %xmm0
    movups %xmm0, (%rbp)
    movq %rax, 16(%rbp)
    xorl %eax, %eax
    jmp .Lowning_divmod_return
.Lowning_divmod_compact_remainder:
    movq %rbp, %rdi
    call numz_compact_owned
    xorl %eax, %eax
    jmp .Lowning_divmod_return
.Lowning_divmod_failed_second:
    movq %r13, 56(%rsp)
    movq $0, 64(%rsp)
    leaq number_numz_backend(%rip), %rax
    movq %rax, 72(%rsp)
    leaq 56(%rsp), %rdi
    call num_destroy
.Lowning_divmod_failed:
    movl $-1, %eax
.Lowning_divmod_return:
    addq $88, %rsp
    .cfi_adjust_cfa_offset -88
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
.Lowning_divmod_general:
    jmp num_divmod_round_fallback
    .cfi_endproc
.size num_divmod_round, .-num_divmod_round
.section .note.GNU-stack,"",@progbits
