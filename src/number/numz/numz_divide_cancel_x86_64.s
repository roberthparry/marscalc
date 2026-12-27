/**
 * @file numz_divide_cancel_x86_64.s
 * @brief Baseline SysV checked quotient cancellation and bounded final-owner construction.
 *
 * Borrowed kernels cancel low digits and prove the complete high residue. Short
 * quotient spans postpone high carries in consumed words, then use the shared
 * fixed-width subtract kernel once. Wider divisors cancel two quotient digits
 * together, retaining independent product carries and sharing scratch traffic.
 * Eight-word rows issue both products before consuming either carry chain.
 * Longer quotient spans retain immediate propagation. No optional instructions
 * or source macros are used.
 * The separate bounded owning entry allocates only the final quotient and lends
 * its stack scratch to the same checked kernel. Even divisors, larger inputs and
 * active temporary scopes retain the complete C construction policy.
 * Bounded scratch copies use overlapping packets without reading outside the
 * borrowed span. Inverse refinement doubles the seed independently of its square.
 * Validated heap handles enter that same body without constructing view objects;
 * original by-value handles remain available for the complete checked fallback.
 * Successful and rejected final owners both use the shared numerical allocator's
 * matching release policy, independently of whether a previous slot is recycled.
 */
.text
.hidden num_owned_allocate
.hidden num_owned_release
.p2align 4
.globl numz_divide_cancel
.type numz_divide_cancel, @function
numz_divide_cancel:
    .cfi_startproc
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
    leaq (%rsi,%rdx,8), %rbp
    movq %rcx, %r13
    movq %r8, %r14
    movq %r9, %r15
    subq %r8, %rdx
    movq $0, (%rdi,%rdx,8)
    incq %rdx
    movq -8(%rbp), %rax
    cmpq -8(%rcx,%r8,8), %rax
    sbbq $0, %rdx
    movq %rdi, (%rsp)
    movq %rdx, 8(%rsp)
    movq %rdx, %r9
    testq %r9, %r9
    jz .Lcancel_failed
    cmpq $4, %r14
    jb .Lcancel_digit
    cmpq %r14, %r9
    ja .Lcancel_digit
    movq %r9, 16(%rsp)
    cmpq $2, %r9
    jae .Lcancel_pair
.Lcancel_digit:
    movq (%r12), %r10
    imulq %r15, %r10
    movq %r10, (%rbx)
    /* The inverse proves the first low product equals the cancelled digit.
     * It has no borrow, and its discarded destination needs no zero store. */
    movq (%r13), %rax
    mulq %r10
    movq %rdx, %r8
    cmpq $4, %r14
    je .Lcancel_fixed
    cmpq $8, %r14
    je .Lcancel_fixed
    movl $1, %edi
.Lcancel_product:
    movq (%r13,%rdi,8), %rax
    mulq %r10
    addq %r8, %rax
    adcq $0, %rdx
    subq %rax, (%r12,%rdi,8)
    adcq $0, %rdx
    movq %rdx, %r8
    incq %rdi
    cmpq %r14, %rdi
    jb .Lcancel_product
    jmp .Lcancel_product_done
.Lcancel_fixed:
    /* Start the next independent product before applying the preceding carry.
     * Four/eight-word rows keep all scheduling in caller-saved registers. */
    movq 8(%r13), %rax
    mulq %r10
    movq %rax, %r11
    movq %rdx, %rcx
    movq 16(%r13), %rax
    mulq %r10
    addq %r8, %r11
    adcq $0, %rcx
    movq 8(%r12), %rdi
    subq %r11, %rdi
    movq %rdi, 8(%r12)
    adcq $0, %rcx
    movq %rax, %r11
    movq %rdx, %r8
    movq 24(%r13), %rax
    mulq %r10
    addq %rcx, %r11
    adcq $0, %r8
    movq 16(%r12), %rdi
    subq %r11, %rdi
    movq %rdi, 16(%r12)
    adcq $0, %r8
    cmpq $4, %r14
    je .Lcancel_fixed_fourth
    movq %rax, %r11
    movq %rdx, %rcx
    movq 32(%r13), %rax
    mulq %r10
    addq %r8, %r11
    adcq $0, %rcx
    movq 24(%r12), %rdi
    subq %r11, %rdi
    movq %rdi, 24(%r12)
    adcq $0, %rcx
    movq %rax, %r11
    movq %rdx, %r8
    movq 40(%r13), %rax
    mulq %r10
    addq %rcx, %r11
    adcq $0, %r8
    movq 32(%r12), %rdi
    subq %r11, %rdi
    movq %rdi, 32(%r12)
    adcq $0, %r8
    movq %rax, %r11
    movq %rdx, %rcx
    movq 48(%r13), %rax
    mulq %r10
    addq %r8, %r11
    adcq $0, %rcx
    movq 40(%r12), %rdi
    subq %r11, %rdi
    movq %rdi, 40(%r12)
    adcq $0, %rcx
    movq %rax, %r11
    movq %rdx, %r8
    movq 56(%r13), %rax
    mulq %r10
    addq %rcx, %r11
    adcq $0, %r8
    movq 48(%r12), %rdi
    subq %r11, %rdi
    movq %rdi, 48(%r12)
    adcq $0, %r8
    addq %r8, %rax
    adcq $0, %rdx
    movq 56(%r12), %rdi
    subq %rax, %rdi
    movq %rdi, 56(%r12)
    adcq $0, %rdx
    movq %rdx, %r8
    movl $8, %edi
    jmp .Lcancel_product_done
.Lcancel_fixed_fourth:
    addq %r8, %rax
    adcq $0, %rdx
    movq 24(%r12), %rdi
    subq %rax, %rdi
    movq %rdi, 24(%r12)
    adcq $0, %rdx
    movq %rdx, %r8
    movl $4, %edi
.Lcancel_product_done:
    cmpq %r14, 8(%rsp)
    ja .Lcancel_immediate_borrow
    /* High carries cannot reach any remaining quotient digit when nq<=nb.
     * Preserve them in consumed low words and subtract the whole vector once. */
    movq %r8, (%r12)
    jmp .Lcancel_next
.Lcancel_immediate_borrow:
    leaq (%r12,%rdi,8), %rdi
    subq %r8, (%rdi)
    jnc .Lcancel_next
.Lcancel_borrow:
    cmpq %rbp, %rdi
    jae .Lcancel_failed
    addq $8, %rdi
    subq $1, (%rdi)
    jc .Lcancel_borrow
.Lcancel_next:
    addq $8, %r12
    addq $8, %rbx
    decq %r9
    jnz .Lcancel_digit
.Lcancel_digits_done:
    movq 8(%rsp), %rcx
    cmpq %r14, %rcx
    ja .Lcancel_verify_start
    movq %rcx, %rax
    shlq $3, %rax
    movq %r12, %rdx
    subq %rax, %rdx
    leaq (%rdx,%r14,8), %rdi
    movq %rdx, %rsi
    movq %rcx, %rdx
    call numz_words_sub_inplace
    testq %rax, %rax
    jz .Lcancel_verify_start
    leaq (%r12,%r14,8), %rdi
.Lcancel_final_borrow:
    cmpq %rbp, %rdi
    ja .Lcancel_failed
    subq $1, (%rdi)
    leaq 8(%rdi), %rdi
    jc .Lcancel_final_borrow
.Lcancel_verify_start:
    xorl %eax, %eax
.Lcancel_verify:
    orq (%r12), %rax
    addq $8, %r12
    cmpq %rbp, %r12
    jbe .Lcancel_verify
    testq %rax, %rax
    jnz .Lcancel_failed
    movq (%rsp), %rdi
    movq 8(%rsp), %rax
.Lcancel_normalise:
    cmpq $0, -8(%rdi,%rax,8)
    jne .Lcancel_return
    decq %rax
    jnz .Lcancel_normalise
    jmp .Lcancel_return
.Lcancel_failed:
    xorl %eax, %eax
.Lcancel_return:
    .cfi_remember_state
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

/* Two quotient digits retain independent product carries and share each high
 * scratch load/store. Deferred carries still occupy their consumed low words. */
.Lcancel_pair:
    movq (%r12), %r10
    imulq %r15, %r10
    movq %r10, (%rbx)
    movq (%r13), %rax
    mulq %r10
    movq %rdx, %r8
    movq 8(%r13), %rax
    mulq %r10
    addq %r8, %rax
    adcq $0, %rdx
    movq 8(%r12), %r11
    subq %rax, %r11
    adcq $0, %rdx
    movq %rdx, %r8
    imulq %r15, %r11
    movq %r11, 8(%rbx)
    movq (%r13), %rax
    mulq %r11
    movq %rdx, %r9
    cmpq $8, %r14
    je .Lcancel_pair_eight
    movl $2, %esi
.Lcancel_pair_product:
    movq (%r13,%rsi,8), %rax
    mulq %r10
    addq %r8, %rax
    adcq $0, %rdx
    movq (%r12,%rsi,8), %rcx
    subq %rax, %rcx
    adcq $0, %rdx
    movq %rdx, %r8
    movq -8(%r13,%rsi,8), %rax
    mulq %r11
    addq %r9, %rax
    adcq $0, %rdx
    subq %rax, %rcx
    adcq $0, %rdx
    movq %rdx, %r9
    movq %rcx, (%r12,%rsi,8)
    incq %rsi
    cmpq %r14, %rsi
    jb .Lcancel_pair_product
.Lcancel_pair_last_product:
    movq -8(%r13,%r14,8), %rax
    mulq %r11
    addq %r9, %rax
    adcq $0, %rdx
    subq %rax, (%r12,%r14,8)
    adcq $0, %rdx
    movq %r8, (%r12)
    movq %rdx, 8(%r12)
    addq $16, %r12
    addq $16, %rbx
    subq $2, 16(%rsp)
    cmpq $2, 16(%rsp)
    jae .Lcancel_pair
    movq 16(%rsp), %r9
    testq %r9, %r9
    jnz .Lcancel_digit
    jmp .Lcancel_digits_done

/* Issue both independent products before consuming either carry chain. */
.Lcancel_pair_eight:
    movq 16(%r13), %rax
    mulq %r10
    movq %rax, %rdi
    movq %rdx, %rsi
    movq 8(%r13), %rax
    mulq %r11
    addq %r8, %rdi
    adcq $0, %rsi
    movq 16(%r12), %rcx
    subq %rdi, %rcx
    adcq $0, %rsi
    movq %rsi, %r8
    addq %r9, %rax
    adcq $0, %rdx
    subq %rax, %rcx
    adcq $0, %rdx
    movq %rdx, %r9
    movq %rcx, 16(%r12)
    movq 24(%r13), %rax
    mulq %r10
    movq %rax, %rdi
    movq %rdx, %rsi
    movq 16(%r13), %rax
    mulq %r11
    addq %r8, %rdi
    adcq $0, %rsi
    movq 24(%r12), %rcx
    subq %rdi, %rcx
    adcq $0, %rsi
    movq %rsi, %r8
    addq %r9, %rax
    adcq $0, %rdx
    subq %rax, %rcx
    adcq $0, %rdx
    movq %rdx, %r9
    movq %rcx, 24(%r12)
    movq 32(%r13), %rax
    mulq %r10
    movq %rax, %rdi
    movq %rdx, %rsi
    movq 24(%r13), %rax
    mulq %r11
    addq %r8, %rdi
    adcq $0, %rsi
    movq 32(%r12), %rcx
    subq %rdi, %rcx
    adcq $0, %rsi
    movq %rsi, %r8
    addq %r9, %rax
    adcq $0, %rdx
    subq %rax, %rcx
    adcq $0, %rdx
    movq %rdx, %r9
    movq %rcx, 32(%r12)
    movq 40(%r13), %rax
    mulq %r10
    movq %rax, %rdi
    movq %rdx, %rsi
    movq 32(%r13), %rax
    mulq %r11
    addq %r8, %rdi
    adcq $0, %rsi
    movq 40(%r12), %rcx
    subq %rdi, %rcx
    adcq $0, %rsi
    movq %rsi, %r8
    addq %r9, %rax
    adcq $0, %rdx
    subq %rax, %rcx
    adcq $0, %rdx
    movq %rdx, %r9
    movq %rcx, 40(%r12)
    movq 48(%r13), %rax
    mulq %r10
    movq %rax, %rdi
    movq %rdx, %rsi
    movq 40(%r13), %rax
    mulq %r11
    addq %r8, %rdi
    adcq $0, %rsi
    movq 48(%r12), %rcx
    subq %rdi, %rcx
    adcq $0, %rsi
    movq %rsi, %r8
    addq %r9, %rax
    adcq $0, %rdx
    subq %rax, %rcx
    adcq $0, %rdx
    movq %rdx, %r9
    movq %rcx, 48(%r12)
    movq 56(%r13), %rax
    mulq %r10
    movq %rax, %rdi
    movq %rdx, %rsi
    movq 48(%r13), %rax
    mulq %r11
    addq %r8, %rdi
    adcq $0, %rsi
    movq 56(%r12), %rcx
    subq %rdi, %rcx
    adcq $0, %rsi
    movq %rsi, %r8
    addq %r9, %rax
    adcq $0, %rdx
    subq %rax, %rcx
    adcq $0, %rdx
    movq %rdx, %r9
    movq %rcx, 56(%r12)
    jmp .Lcancel_pair_last_product
    .cfi_endproc
.size numz_divide_cancel, .-numz_divide_cancel

.p2align 4
.globl numz_divide_low_odd
.type numz_divide_low_odd, @function
numz_divide_low_odd:
    .cfi_startproc
    pushq %rbx
    .cfi_adjust_cfa_offset 8
    .cfi_offset %rbx, -16
    movq %rcx, %rbx
    movq %rdx, %r9
.Ldivide_low_row:
    movq (%rsi), %rax
    imulq %r8, %rax
    movq %rax, (%rdi)
    cmpq $1, %r9
    je .Ldivide_low_done
    movq %rax, %r10
    mulq (%rbx)
    movq %rdx, %r11
    movl $1, %ecx
.Ldivide_low_product:
    movq (%rbx,%rcx,8), %rax
    mulq %r10
    addq %r11, %rax
    adcq $0, %rdx
    subq %rax, (%rsi,%rcx,8)
    adcq $0, %rdx
    movq %rdx, %r11
    incq %rcx
    cmpq %r9, %rcx
    jb .Ldivide_low_product
    addq $8, %rdi
    addq $8, %rsi
    decq %r9
    jmp .Ldivide_low_row
.Ldivide_low_done:
    popq %rbx
    .cfi_adjust_cfa_offset -8
    .cfi_restore %rbx
    ret
    .cfi_endproc
.size numz_divide_low_odd, .-numz_divide_low_odd
/* Fill a proved wide quotient owner once. Even divisors, larger scratch and active scopes retain C policy. */
.p2align 4
.globl numz_divexact_span_owned
.hidden numz_divexact_span_owned
.type numz_divexact_span_owned, @function
numz_divexact_span_owned:
    .cfi_startproc
    endbr64
    movzbl 16(%rsi), %ecx
    xorb 16(%rdx), %cl
    leaq numz_divexact_span_owned_fallback(%rip), %r11
    jmp .Lexact_owner_check

.p2align 4
.globl numz_divexact_heap_owned
.hidden numz_divexact_heap_owned
.type numz_divexact_heap_owned, @function
numz_divexact_heap_owned:
    endbr64
    movq 8(%rsp), %rsi
    movq 32(%rsp), %rdx
    movzbl 31(%rsi), %ecx
    xorb 31(%rdx), %cl
    shrl $7, %ecx
    addq $8, %rsi
    addq $8, %rdx
    leaq numz_divexact_checked_owned(%rip), %r11
.Lexact_owner_check:
    cmpq $31, 8(%rsi)
    ja .Lexact_owner_fallback
    cmpq $2, 8(%rdx)
    jb .Lexact_owner_fallback
    movq (%rdx), %rax
    testb $1, (%rax)
    jz .Lexact_owner_fallback
    movq num_scope_current@gottpoff(%rip), %rax
    cmpq $0, %fs:(%rax)
    jne .Lexact_owner_fallback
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
    movq %rsi, %r12
    movq %rdx, %r13
    movb %cl, 8(%rbx)
    subq $256, %rsp
    .cfi_adjust_cfa_offset 256
    movq 8(%rsi), %rdi
    subq 8(%rdx), %rdi
    leaq 48(,%rdi,8), %rdi
    call num_owned_allocate
    testq %rax, %rax
    jz .Lexact_owner_failed
    movzbl 8(%rbx), %r9d
    movq %rax, %xmm0
    movups %xmm0, (%rbx)
    leaq number_numz_backend(%rip), %rdx
    movq %rdx, 16(%rbx)
    movq $0, (%rax)
    leaq 32(%rax), %rdx
    movq %rdx, 8(%rax)
    movq 8(%r12), %rcx
    subq 8(%r13), %rcx
    addq $2, %rcx
    movq %rcx, 16(%rax)
    leal 1(%r9,%r9), %edx
    shlq $62, %rdx
    orq %rcx, %rdx
    movq %rdx, 24(%rax)
    movq %rsp, %rdi
    movq (%r12), %rsi
    movq 8(%r12), %rdx
    movq $0, (%rsp,%rdx,8)
    cmpq $16, %rdx
    ja .Lexact_copy_general
    cmpq $8, %rdx
    jbe .Lexact_copy_head_tail
    movdqu 32(%rsi), %xmm0
    movdqu 48(%rsi), %xmm1
    movdqu -64(%rsi,%rdx,8), %xmm2
    movdqu -48(%rsi,%rdx,8), %xmm3
    movups %xmm0, 32(%rdi)
    movups %xmm1, 48(%rdi)
    movups %xmm2, -64(%rdi,%rdx,8)
    movups %xmm3, -48(%rdi,%rdx,8)
.Lexact_copy_head_tail:
    /* At least five words reach this owner; overlapping packets stay in bounds. */
    movdqu (%rsi), %xmm0
    movdqu 16(%rsi), %xmm1
    movdqu -32(%rsi,%rdx,8), %xmm2
    movdqu -16(%rsi,%rdx,8), %xmm3
    movups %xmm0, (%rdi)
    movups %xmm1, 16(%rdi)
    movups %xmm2, -32(%rdi,%rdx,8)
    movups %xmm3, -16(%rdi,%rdx,8)
    jmp .Lexact_copy_done
.Lexact_copy_general:
    call numz_words_copy
.Lexact_copy_done:
    movq (%r13), %rcx
    movq (%rcx), %r10
    movzbl %r10b, %eax
    shrl $1, %eax
    leaq numz_odd_inverse_bytes(%rip), %r9
    movzbl (%r9,%rax), %r9d
    movl %r9d, %eax
    imull %r9d, %eax
    addl %r9d, %r9d
    imull %r10d, %eax
    subl %eax, %r9d
    movl %r9d, %eax
    imull %r9d, %eax
    addl %r9d, %r9d
    imull %r10d, %eax
    subl %eax, %r9d
    movq %r9, %rax
    imulq %r9, %rax
    addq %r9, %r9
    imulq %r10, %rax
    subq %rax, %r9
    movq (%rbx), %rdi
    addq $32, %rdi
    movq %rsp, %rsi
    movq 8(%r12), %rdx
    movq 8(%r13), %r8
    call numz_divide_cancel
    testq %rax, %rax
    jz .Lexact_owner_inexact
    movq (%rbx), %rdx
    movq %rax, 16(%rdx)
.Lexact_owner_return:
    .cfi_remember_state
    movq %rbx, %rax
    addq $256, %rsp
    .cfi_adjust_cfa_offset -256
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
.Lexact_owner_inexact:
    movq (%rbx), %rdi
    call num_owned_release
    call __errno_location@PLT
    movl $33, (%rax)
.Lexact_owner_failed:
    pxor %xmm0, %xmm0
    movups %xmm0, (%rbx)
    movq $0, 16(%rbx)
    jmp .Lexact_owner_return
    .cfi_endproc
.size numz_divexact_span_owned, .-numz_divexact_span_owned
.size numz_divexact_heap_owned, .-numz_divexact_heap_owned

.p2align 4
.type .Lexact_owner_fallback, @function
.Lexact_owner_fallback:
    .cfi_startproc
    jmp *%r11
    .cfi_endproc
.size .Lexact_owner_fallback, .-.Lexact_owner_fallback

.section .note.GNU-stack,"",@progbits
