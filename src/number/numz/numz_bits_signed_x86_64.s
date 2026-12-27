/**
 * @file numz_bits_signed_x86_64.s
 * @brief Allocation-free baseline x86-64 logical kernels for signed magnitude spans.
 *
 * Resolve low zero prefixes before processing ordinary logical tails. Shared
 * sign plans select direct AND, OR and XOR identities without constructing
 * either complete two's-complement input. Mixed XOR shares OR's final carry
 * and normalisation; dense AND resolves the decrement inside its first pair.
 * These leaf methods use only caller-saved registers,
 * read significant input words only, and return a normalised magnitude length.
 * The owner supplies its sign and exact output capacity; inputs may share
 * storage, but output is disjoint. No owner layout or numerical policy is copied.
 */
.text
.p2align 4
.globl numz_bitwise_dense_and_mixed
.hidden numz_bitwise_dense_and_mixed
.type numz_bitwise_dense_and_mixed, @function
numz_bitwise_dense_and_mixed:
    .cfi_startproc
    endbr64
    movq %rdx, %rax
    cmpq $1, %rax
    je .Land_dense_single
    movdqu (%rcx), %xmm0
    pcmpeqd %xmm1, %xmm1
    pxor %xmm1, %xmm0
    paddq .Lsigned_low_one(%rip), %xmm0
    movdqu (%rsi), %xmm1
    pand %xmm1, %xmm0
    movups %xmm0, (%rdi)
    cmpq $4, %rax
    je .Land_dense_four
    movl $2, %r9d
.Land_dense_pairs:
    leaq 1(%r9), %rdx
    cmpq %rax, %rdx
    jae .Land_dense_tail
    movdqu (%rcx,%r9,8), %xmm0
    movdqu (%rsi,%r9,8), %xmm1
    pandn %xmm1, %xmm0
    movups %xmm0, (%rdi,%r9,8)
    addq $2, %r9
    jmp .Land_dense_pairs
.Land_dense_tail:
    cmpq %rax, %r9
    jae .Land_dense_normalise
    movq (%rcx,%r9,8), %rdx
    notq %rdx
    andq (%rsi,%r9,8), %rdx
    movq %rdx, (%rdi,%r9,8)
    jmp .Land_dense_normalise
.Land_dense_four:
    movdqu 16(%rcx), %xmm0
    movdqu 16(%rsi), %xmm1
    pandn %xmm1, %xmm0
    movups %xmm0, 16(%rdi)
    jmp .Land_dense_normalise
.Land_dense_single:
    movq (%rcx), %rdx
    negq %rdx
    andq (%rsi), %rdx
    movq %rdx, (%rdi)
.Land_dense_normalise:
    cmpq $0, -8(%rdi,%rax,8)
    jne .Land_dense_return
    decq %rax
    jnz .Land_dense_normalise
.Land_dense_return:
    ret
    .cfi_endproc
.size numz_bitwise_dense_and_mixed, .-numz_bitwise_dense_and_mixed

.p2align 4
.globl numz_bitwise_dense_or_mixed
.hidden numz_bitwise_dense_or_mixed
.type numz_bitwise_dense_or_mixed, @function
numz_bitwise_dense_or_mixed:
    .cfi_startproc
    endbr64
    movq %r8, %r10
    cmpq $4, %r8
    je .Lor_dense_four
    cmpq $1, %r8
    jne .Lor_mixed_low_pair
    movq (%rcx), %rax
    decq %rax
    movq (%rsi), %rdx
    notq %rdx
    andq %rdx, %rax
    incq %rax
    movq %rax, (%rdi)
    movl $1, %eax
    ret
.Lor_dense_four:
    movq (%rcx), %rax
    decq %rax
    movq (%rsi), %rdx
    notq %rdx
    andq %rdx, %rax
    incq %rax
    movq %rax, (%rdi)
    movdqu 8(%rsi), %xmm0
    movdqu 8(%rcx), %xmm1
    pandn %xmm1, %xmm0
    movups %xmm0, 8(%rdi)
    movq 24(%rsi), %rdx
    notq %rdx
    andq 24(%rcx), %rdx
    movq %rdx, 24(%rdi)
    movq %r8, %rax
    jmp .Lor_mixed_top
    .cfi_endproc
.size numz_bitwise_dense_or_mixed, .-numz_bitwise_dense_or_mixed

.p2align 4
.globl numz_bitwise_signed_or_mixed
.hidden numz_bitwise_signed_or_mixed
.type numz_bitwise_signed_or_mixed, @function
numz_bitwise_signed_or_mixed:
    .cfi_startproc
    endbr64
    cmpq $2, %rdx
    jb .Lor_mixed_general
    cmpq $2, %r8
    jb .Lor_mixed_general
    cmpq $0, (%rcx)
    je .Lor_mixed_general
    movq %rdx, %r10
    cmpq %r8, %r10
    cmovaq %r8, %r10
    jmp .Lor_mixed_low_pair
.Lor_mixed_general:
    movq %rdx, %r10
    cmpq %r8, %r10
    cmovaq %r8, %r10
    xorl %r9d, %r9d
    pxor %xmm2, %xmm2
.Lor_mixed_prefix:
    movq (%rcx,%r9,8), %r11
    testq %r11, %r11
    jnz .Lor_mixed_first
    movq $-1, %rax
    cmpq %rdx, %r9
    jae .Lor_mixed_zero_extension
    movq (%rsi,%r9,8), %rax
    testq %rax, %rax
    jnz .Lor_mixed_prefix_complement
.Lor_mixed_zero_extension:
    movq %xmm2, %rax
    cmpq %rax, %r9
    jne .Lor_mixed_zero_complement
    movq $0, (%rdi,%r9,8)
    incq %r9
    movq %r9, %xmm2
    jmp .Lor_mixed_prefix
.Lor_mixed_zero_complement:
    movq $-1, %rax
    jmp .Lor_mixed_prefix_store
.Lor_mixed_prefix_complement:
    notq %rax
.Lor_mixed_prefix_store:
    movq %rax, (%rdi,%r9,8)
    incq %r9
    jmp .Lor_mixed_prefix
.Lor_mixed_first:
    decq %r11
    cmpq %rdx, %r9
    jae .Lor_mixed_first_store
    movq (%rsi,%r9,8), %rax
    notq %rax
    andq %rax, %r11
.Lor_mixed_first_store:
    xorl %edx, %edx
    movq %xmm2, %rax
    cmpq %rax, %r9
    jne .Lor_mixed_low_store
    incq %r11
    incl %edx
.Lor_mixed_low_store:
    movq %r11, (%rdi,%r9,8)
    incq %r9
    jmp .Lor_mixed_pairs
.Lor_mixed_low_pair:
    movdqu (%rsi), %xmm0
    movdqu (%rcx), %xmm1
    psubq .Lsigned_low_one(%rip), %xmm1
    pandn %xmm1, %xmm0
    paddq .Lsigned_low_one(%rip), %xmm0
    movups %xmm0, (%rdi)
    movl $2, %r9d
    movl $1, %edx
.Lor_mixed_pairs:
    leaq 1(%r9), %rax
    cmpq %r10, %rax
    jae .Lor_mixed_single
    movdqu (%rsi,%r9,8), %xmm0
    movdqu (%rcx,%r9,8), %xmm1
    pandn %xmm1, %xmm0
    movups %xmm0, (%rdi,%r9,8)
    addq $2, %r9
    jmp .Lor_mixed_pairs
.Lor_mixed_single:
    cmpq %r10, %r9
    jae .Lor_mixed_copy
    movq (%rsi,%r9,8), %rax
    notq %rax
    andq (%rcx,%r9,8), %rax
    movq %rax, (%rdi,%r9,8)
    incq %r9
.Lor_mixed_copy:
    leaq 1(%r9), %rax
    cmpq %r8, %rax
    jae .Lor_mixed_copy_single
    movdqu (%rcx,%r9,8), %xmm0
    movups %xmm0, (%rdi,%r9,8)
    addq $2, %r9
    jmp .Lor_mixed_copy
.Lor_mixed_copy_single:
    cmpq %r8, %r9
    jae .Lor_mixed_copy_finish
    movq (%rcx,%r9,8), %rax
    movq %rax, (%rdi,%r9,8)
    incq %r9
    jmp .Lor_mixed_copy
.Lor_mixed_copy_finish:
    testl %edx, %edx
    jnz .Lor_mixed_normalise
    movq %xmm2, %r9
    jmp .Lor_mixed_increment
.Lor_mixed_increment_start:
    xorl %r9d, %r9d
.Lor_mixed_increment:
    addq $1, (%rdi,%r9,8)
    jnz .Lor_mixed_normalise
    incq %r9
    cmpq %r8, %r9
    jb .Lor_mixed_increment
    movq $1, (%rdi,%r8,8)
    incq %r8
.Lor_mixed_normalise:
    movq %r8, %rax
.Lor_mixed_top:
    cmpq $0, -8(%rdi,%rax,8)
    jne .Lor_mixed_return
    decq %rax
    jnz .Lor_mixed_top
.Lor_mixed_return:
    ret
    .cfi_endproc
.size numz_bitwise_signed_or_mixed, .-numz_bitwise_signed_or_mixed

.p2align 4
.globl numz_bitwise_signed_or_negative
.hidden numz_bitwise_signed_or_negative
.type numz_bitwise_signed_or_negative, @function
numz_bitwise_signed_or_negative:
    .cfi_startproc
    endbr64
    movq %rdx, %rax
    cmpq %r8, %rax
    cmovaq %r8, %rax
    xorl %r9d, %r9d
.Lor_negative_left_prefix:
    cmpq $0, (%rsi,%r9,8)
    jne .Lor_negative_right_start
    incq %r9
    jmp .Lor_negative_left_prefix
.Lor_negative_right_start:
    xorl %r10d, %r10d
.Lor_negative_right_prefix:
    cmpq $0, (%rcx,%r10,8)
    jne .Lor_negative_order
    incq %r10
    jmp .Lor_negative_right_prefix
.Lor_negative_order:
    cmpq %r10, %r9
    jbe .Lor_negative_zero_start
    xchgq %r9, %r10
    xchgq %rsi, %rcx
.Lor_negative_zero_start:
    xorl %r8d, %r8d
.Lor_negative_zero:
    cmpq %r9, %r8
    jae .Lor_negative_first
    movq $0, (%rdi,%r8,8)
    incq %r8
    jmp .Lor_negative_zero
.Lor_negative_first:
    movq (%rsi,%r9,8), %r11
    cmpq %r10, %r9
    jne .Lor_negative_first_store
    decq %r11
    movq (%rcx,%r9,8), %rdx
    decq %rdx
    andq %rdx, %r11
    incq %r11
.Lor_negative_first_store:
    movq %r11, (%rdi,%r9,8)
    leaq 1(%r9), %r8
    movq %r10, %rdx
    cmpq %rax, %rdx
    cmovaq %rax, %rdx
.Lor_negative_copy:
    cmpq %rdx, %r8
    jae .Lor_negative_second
    movq (%rsi,%r8,8), %r11
    movq %r11, (%rdi,%r8,8)
    incq %r8
    jmp .Lor_negative_copy
.Lor_negative_second:
    cmpq %r10, %r9
    je .Lor_negative_pairs
    cmpq %rax, %r8
    jae .Lor_negative_normalise
    movq (%rcx,%r8,8), %r11
    decq %r11
    andq (%rsi,%r8,8), %r11
    movq %r11, (%rdi,%r8,8)
    incq %r8
.Lor_negative_pairs:
    leaq 1(%r8), %r11
    cmpq %rax, %r11
    jae .Lor_negative_single
    movdqu (%rsi,%r8,8), %xmm0
    movdqu (%rcx,%r8,8), %xmm1
    pand %xmm1, %xmm0
    movups %xmm0, (%rdi,%r8,8)
    addq $2, %r8
    jmp .Lor_negative_pairs
.Lor_negative_single:
    cmpq %rax, %r8
    jae .Lor_negative_normalise
    movq (%rsi,%r8,8), %r11
    andq (%rcx,%r8,8), %r11
    movq %r11, (%rdi,%r8,8)
.Lor_negative_normalise:
    cmpq $0, -8(%rdi,%rax,8)
    jne .Lor_negative_return
    decq %rax
    jnz .Lor_negative_normalise
.Lor_negative_return:
    ret
    .cfi_endproc
.size numz_bitwise_signed_or_negative, .-numz_bitwise_signed_or_negative

.p2align 4
.globl numz_bitwise_signed_xor_mixed
.hidden numz_bitwise_signed_xor_mixed
.type numz_bitwise_signed_xor_mixed, @function
numz_bitwise_signed_xor_mixed:
    .cfi_startproc
    endbr64
    movq %rdx, %r10
    cmpq %r8, %r10
    cmovaq %r8, %r10
    xorl %r9d, %r9d
.Lxor_mixed_prefix:
    movq (%rcx,%r9,8), %r11
    testq %r11, %r11
    jnz .Lxor_mixed_first
    movq $-1, %rax
    cmpq %rdx, %r9
    jae .Lxor_mixed_prefix_store
    movq (%rsi,%r9,8), %rax
    notq %rax
.Lxor_mixed_prefix_store:
    movq %rax, (%rdi,%r9,8)
    incq %r9
    jmp .Lxor_mixed_prefix
.Lxor_mixed_first:
    decq %r11
    cmpq %rdx, %r9
    jae .Lxor_mixed_first_store
    xorq (%rsi,%r9,8), %r11
.Lxor_mixed_first_store:
    movq %r11, (%rdi,%r9,8)
    incq %r9
.Lxor_mixed_pairs:
    leaq 1(%r9), %rax
    cmpq %r10, %rax
    jae .Lxor_mixed_single
    movdqu (%rsi,%r9,8), %xmm0
    movdqu (%rcx,%r9,8), %xmm1
    pxor %xmm1, %xmm0
    movups %xmm0, (%rdi,%r9,8)
    addq $2, %r9
    jmp .Lxor_mixed_pairs
.Lxor_mixed_single:
    cmpq %r10, %r9
    jae .Lxor_mixed_tail
    movq (%rsi,%r9,8), %rax
    xorq (%rcx,%r9,8), %rax
    movq %rax, (%rdi,%r9,8)
    incq %r9
.Lxor_mixed_tail:
    movq %rsi, %r11
    cmpq %r8, %rdx
    cmovbq %rcx, %r11
    cmpq %rdx, %r8
    cmovbq %rdx, %r8
.Lxor_mixed_copy:
    leaq 1(%r9), %rax
    cmpq %r8, %rax
    jae .Lxor_mixed_copy_single
    movdqu (%r11,%r9,8), %xmm0
    movups %xmm0, (%rdi,%r9,8)
    addq $2, %r9
    jmp .Lxor_mixed_copy
.Lxor_mixed_copy_single:
    cmpq %r8, %r9
    jae .Lor_mixed_increment_start
    movq (%r11,%r9,8), %rax
    movq %rax, (%rdi,%r9,8)
    jmp .Lor_mixed_increment_start
    .cfi_endproc
.size numz_bitwise_signed_xor_mixed, .-numz_bitwise_signed_xor_mixed

.p2align 4
.globl numz_bitwise_signed_and_mixed
.hidden numz_bitwise_signed_and_mixed
.type numz_bitwise_signed_and_mixed, @function
numz_bitwise_signed_and_mixed:
    .cfi_startproc
    endbr64
    xorl %r9d, %r9d
    movq %rdx, %r10
    cmpq %r8, %r10
    cmovaq %r8, %r10
.Land_mixed_prefix:
    cmpq %rdx, %r9
    jae .Land_mixed_normalise
    movq (%rcx,%r9,8), %rax
    testq %rax, %rax
    jnz .Land_mixed_first
    movq $0, (%rdi,%r9,8)
    incq %r9
    jmp .Land_mixed_prefix
.Land_mixed_first:
    negq %rax
    andq (%rsi,%r9,8), %rax
    movq %rax, (%rdi,%r9,8)
    incq %r9
.Land_mixed_pairs:
    leaq 1(%r9), %rax
    cmpq %r10, %rax
    jae .Land_mixed_single
    movdqu (%rcx,%r9,8), %xmm0
    movdqu (%rsi,%r9,8), %xmm1
    pandn %xmm1, %xmm0
    movups %xmm0, (%rdi,%r9,8)
    addq $2, %r9
    jmp .Land_mixed_pairs
.Land_mixed_single:
    cmpq %r10, %r9
    jae .Land_mixed_copy
    movq (%rcx,%r9,8), %rax
    notq %rax
    andq (%rsi,%r9,8), %rax
    movq %rax, (%rdi,%r9,8)
    incq %r9
.Land_mixed_copy:
    leaq 1(%r9), %rax
    cmpq %rdx, %rax
    jae .Land_mixed_copy_single
    movdqu (%rsi,%r9,8), %xmm0
    movups %xmm0, (%rdi,%r9,8)
    addq $2, %r9
    jmp .Land_mixed_copy
.Land_mixed_copy_single:
    cmpq %rdx, %r9
    jae .Land_mixed_normalise
    movq (%rsi,%r9,8), %rax
    movq %rax, (%rdi,%r9,8)
.Land_mixed_normalise:
    movq %rdx, %rax
    testq %rax, %rax
    jz .Land_mixed_return
.Land_mixed_top:
    cmpq $0, -8(%rdi,%rax,8)
    jne .Land_mixed_return
    decq %rax
    jnz .Land_mixed_top
.Land_mixed_return:
    ret
    .cfi_endproc
.size numz_bitwise_signed_and_mixed, .-numz_bitwise_signed_and_mixed

.p2align 4
.globl numz_bitwise_signed_and_negative
.hidden numz_bitwise_signed_and_negative
.type numz_bitwise_signed_and_negative, @function
numz_bitwise_signed_and_negative:
    .cfi_startproc
    endbr64
    movq %rdx, %rax
    cmpq %r8, %rax
    cmovbq %r8, %rax
    movq %rax, %xmm2
    xorl %r9d, %r9d
.Land_negative_left_prefix:
    cmpq $0, (%rsi,%r9,8)
    jne .Land_negative_right_start
    incq %r9
    jmp .Land_negative_left_prefix
.Land_negative_right_start:
    xorl %r10d, %r10d
.Land_negative_right_prefix:
    cmpq $0, (%rcx,%r10,8)
    jne .Land_negative_order
    incq %r10
    jmp .Land_negative_right_prefix
.Land_negative_order:
    cmpq %r10, %r9
    jae .Land_negative_zero_start
    xchgq %r9, %r10
    xchgq %rsi, %rcx
    xchgq %rdx, %r8
.Land_negative_zero_start:
    xorl %r11d, %r11d
.Land_negative_zero:
    cmpq %r9, %r11
    jae .Land_negative_first
    movq $0, (%rdi,%r11,8)
    incq %r11
    jmp .Land_negative_zero
.Land_negative_first:
    movq (%rsi,%r9,8), %r11
    decq %r11
    xorl %eax, %eax
    cmpq %r8, %r9
    jae .Land_negative_first_store
    movq (%rcx,%r9,8), %rax
    cmpq %r10, %r9
    jne .Land_negative_first_store
    decq %rax
.Land_negative_first_store:
    orq %rax, %r11
    movq %r11, (%rdi,%r9,8)
    movq %rsi, %r10
    cmpq %r8, %rdx
    cmovbq %rcx, %r10
    cmovaq %r8, %rdx
    movq %xmm2, %rax
    movq %r9, %xmm2
    incq %r9
.Land_negative_pairs:
    leaq 1(%r9), %r11
    cmpq %rdx, %r11
    jae .Land_negative_single
    movdqu (%rsi,%r9,8), %xmm0
    movdqu (%rcx,%r9,8), %xmm1
    por %xmm1, %xmm0
    movups %xmm0, (%rdi,%r9,8)
    addq $2, %r9
    jmp .Land_negative_pairs
.Land_negative_single:
    cmpq %rdx, %r9
    jae .Land_negative_copy
    movq (%rsi,%r9,8), %r11
    orq (%rcx,%r9,8), %r11
    movq %r11, (%rdi,%r9,8)
    incq %r9
.Land_negative_copy:
    leaq 1(%r9), %r11
    cmpq %rax, %r11
    jae .Land_negative_copy_single
    movdqu (%r10,%r9,8), %xmm0
    movups %xmm0, (%rdi,%r9,8)
    addq $2, %r9
    jmp .Land_negative_copy
.Land_negative_copy_single:
    cmpq %rax, %r9
    jae .Land_negative_increment_start
    movq (%r10,%r9,8), %r11
    movq %r11, (%rdi,%r9,8)
.Land_negative_increment_start:
    movq %xmm2, %r9
.Land_negative_increment:
    addq $1, (%rdi,%r9,8)
    jnz .Land_negative_return
    incq %r9
    cmpq %rax, %r9
    jb .Land_negative_increment
    movq $1, (%rdi,%rax,8)
    incq %rax
.Land_negative_return:
    ret
    .cfi_endproc
.size numz_bitwise_signed_and_negative, .-numz_bitwise_signed_and_negative
.section .rodata
.p2align 4
.Lsigned_low_one:
    .quad 1, 0
.section .note.GNU-stack,"",@progbits
