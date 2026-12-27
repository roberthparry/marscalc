/*
 * @file numf_integral_x86_64.s
 * @brief Complete SysV integer-rounding wrappers with C-owned digits and publication fallbacks.
 *
 * Concrete dispatch validates each floating input before entry. Three operation labels share one
 * register-only result wrapper; the numerical owner remains in numf_integral_value(). A persistent
 * result outside an automatic scope acquire-loads its once-published integer-presentation row.
 * A NULL cache follows the original synchronised initialiser. Temporary/scoped results retain the
 * complete C escape/registration policy; the x86-64 ordinary load implements acquire ordering.
 * No local data buffer or copied public handle is created. Callee-saved registers, stack alignment,
 * unwind information and indirect-entry protection follow the normal x86-64 SysV contract. The one
 * lifetime-byte offset is asserted by the owning C implementation. Public interfaces remain unchanged;
 * numf_arithmetic.h declares the same-module C boundaries and portable wrappers remain available.
 */
.text
.hidden numf_integral_value
.hidden numf_integral_publish
.hidden num_integral_float_backend
.p2align 4
.globl num_float_floor
.type num_float_floor, @function
num_float_floor:
    .cfi_startproc
    endbr64
    xorl %esi, %esi
    jmp .Lnumf_integral_entry
    .cfi_endproc
.size num_float_floor, .-num_float_floor

.p2align 4
.globl num_float_ceil
.type num_float_ceil, @function
num_float_ceil:
    .cfi_startproc
    endbr64
    movl $1, %esi
    jmp .Lnumf_integral_entry
    .cfi_endproc
.size num_float_ceil, .-num_float_ceil

.p2align 4
.globl num_float_round
.type num_float_round, @function
num_float_round:
    .cfi_startproc
    endbr64
    movl $2, %esi
    jmp .Lnumf_integral_entry
    .cfi_endproc
.size num_float_round, .-num_float_round

.p2align 4
.type .Lnumf_integral_entry, @function
.Lnumf_integral_entry:
    .cfi_startproc
    pushq %r12
    .cfi_adjust_cfa_offset 8
    .cfi_offset %r12, -16
    pushq %r13
    .cfi_adjust_cfa_offset 8
    .cfi_offset %r13, -24
    subq $8, %rsp
    .cfi_adjust_cfa_offset 8
    movq %rdi, %r12
    movq 48(%rsp), %rax
    leaq 32(%rsp), %rdx
    movq 32(%rsp), %rdi
    /* Byte39 is the floating row's inline-storage flag; the complete value then
     * occupies these two argument words rather than an owning payload pointer. */
    cmpb $0, 39(%rax)
    cmovne %rdx, %rdi
    call numf_integral_value
    movq %rax, %r13
    testq %rax, %rax
    jz .Lnumf_integral_invalid
    testb $0xfb, 28(%rax)
    jne .Lnumf_integral_fallback
    movq num_scope_current@gottpoff(%rip), %rax
    cmpq $0, %fs:(%rax)
    jne .Lnumf_integral_fallback
    movq num_integral_float_backend@GOTPCREL(%rip), %rax
    movq (%rax), %rax
    testq %rax, %rax
    jnz .Lnumf_integral_row_ready
    xorl %edi, %edi
    call num_integral_backend@PLT
.Lnumf_integral_row_ready:
    movq %r13, (%r12)
    movq $0, 8(%r12)
    movq %rax, 16(%r12)
    movq %r12, %rax
    jmp .Lnumf_integral_return

.Lnumf_integral_invalid:
    pxor %xmm0, %xmm0
    movups %xmm0, (%r12)
    movq $0, 16(%r12)
    movq %r12, %rax
    jmp .Lnumf_integral_return

.Lnumf_integral_fallback:
    movq %r12, %rdi
    movq %r13, %rsi
    call numf_integral_publish

.Lnumf_integral_return:
    addq $8, %rsp
    .cfi_adjust_cfa_offset -8
    popq %r13
    .cfi_adjust_cfa_offset -8
    .cfi_restore %r13
    popq %r12
    .cfi_adjust_cfa_offset -8
    .cfi_restore %r12
    ret
    .cfi_endproc
.size .Lnumf_integral_entry, .-.Lnumf_integral_entry
.section .note.GNU-stack,"",@progbits
