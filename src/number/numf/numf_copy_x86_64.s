/**
 * @file numf_copy_x86_64.s
 * @brief Complete native copies and sign copies of detached ordinary floating owners.
 *
 * Validated finite snapshots above53 bits acquire one allocation and copy their captured digits
 * directly into its final lifetime. Inline values, lazy constants, classified values and active
 * scopes retain the complete owning C policy. Both entry points share admission, allocation,
 * vector word movement and publication; the sign action changes only the final copied byte.
 * Private offsets and action values are asserted by the owning numf.c implementation.
 * No numerical operation, default, source storage or floating environment is changed.
 */
.text
.hidden number_numf_backend
.hidden num_scope_current
.hidden num_float_clone_fallback
.hidden num_float_with_sign_fallback
.hidden num_owned_allocate

.p2align 4
.globl num_float_clone
.type num_float_clone, @function
num_float_clone:
    .cfi_startproc
    endbr64
    xorl %r10d, %r10d
.Lfloat_copy_admit:
    movq 24(%rsp), %rax
    cmpb $0, 39(%rax)
    jne .Lfloat_copy_fallback
    movq 8(%rsp), %r8
    cmpb $0, 27(%r8)
    jne .Lfloat_copy_fallback
    cmpb $3, 25(%r8)
    jae .Lfloat_copy_fallback
    cmpq $53, (%r8)
    jbe .Lfloat_copy_fallback
    movq num_scope_current@gottpoff(%rip), %rax
    cmpq $0, %fs:(%rax)
    jne .Lfloat_copy_fallback
    movzbl 24(%r8), %edx
    testl %r10d, %r10d
    jz .Lfloat_copy_ready
    testl %esi, %esi
    jz .Lfloat_copy_reverse
    setl %dl
    jmp .Lfloat_copy_ready
.Lfloat_copy_reverse:
    xorl $1, %edx
.Lfloat_copy_ready:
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
    movq %r8, %r12
    movl %edx, %r13d
    movq 8(%r12), %rax
    movl $2, %edx
    cmpq %rdx, %rax
    cmovbq %rdx, %rax
    leaq 32(,%rax,8), %rdi
    call num_owned_allocate
    testq %rax, %rax
    jz .Lfloat_copy_failed
    movq %rax, %r8
    movdqu (%r12), %xmm0
    movdqu 16(%r12), %xmm1
    movdqu %xmm0, (%r8)
    movdqu %xmm1, 16(%r8)
    movb %r13b, 24(%r8)
    movb $4, 28(%r8)
    movq 8(%r12), %rdx
    movl $2, %eax
    cmpq %rax, %rdx
    cmovbq %rax, %rdx
    leaq 32(%r12), %rsi
    leaq 32(%r8), %rdi
    movq %rdx, %rcx
    shrq $3, %rcx
    jz .Lfloat_copy_tail
.p2align 4
.Lfloat_copy_block:
    movdqu (%rsi), %xmm0
    movdqu 16(%rsi), %xmm1
    movdqu 32(%rsi), %xmm2
    movdqu 48(%rsi), %xmm3
    movdqu %xmm0, (%rdi)
    movdqu %xmm1, 16(%rdi)
    movdqu %xmm2, 32(%rdi)
    movdqu %xmm3, 48(%rdi)
    addq $64, %rsi
    addq $64, %rdi
    decq %rcx
    jnz .Lfloat_copy_block
.Lfloat_copy_tail:
    testb $4, %dl
    jz .Lfloat_copy_pair
    movdqu (%rsi), %xmm0
    movdqu 16(%rsi), %xmm1
    movdqu %xmm0, (%rdi)
    movdqu %xmm1, 16(%rdi)
    addq $32, %rsi
    addq $32, %rdi
.Lfloat_copy_pair:
    testb $2, %dl
    jz .Lfloat_copy_word
    movdqu (%rsi), %xmm0
    movdqu %xmm0, (%rdi)
    addq $16, %rsi
    addq $16, %rdi
.Lfloat_copy_word:
    testb $1, %dl
    jz .Lfloat_copy_publish
    movq (%rsi), %rax
    movq %rax, (%rdi)
.Lfloat_copy_publish:
    movq %r8, (%rbx)
    movq $0, 8(%rbx)
    leaq number_numf_backend(%rip), %rax
    movq %rax, 16(%rbx)
    jmp .Lfloat_copy_return
.Lfloat_copy_failed:
    pxor %xmm0, %xmm0
    movups %xmm0, (%rbx)
    movq $0, 16(%rbx)
.Lfloat_copy_return:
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
.Lfloat_copy_fallback:
    testl %r10d, %r10d
    jnz num_float_with_sign_fallback
    jmp num_float_clone_fallback
    .cfi_endproc
.size num_float_clone, .-num_float_clone

.p2align 4
.globl num_float_with_sign
.type num_float_with_sign, @function
num_float_with_sign:
    .cfi_startproc
    endbr64
    movl $1, %r10d
    jmp .Lfloat_copy_admit
    .cfi_endproc
.size num_float_with_sign, .-num_float_with_sign
.section .note.GNU-stack,"",@progbits
