/**
 * @file number_probability_x86_64.s
 * @brief Complete SysV x86-64 owning entries for the shared Gaussian operation family.
 *
 * Each public entry selects its operation and validates the existing handle's table.
 * Floating sources tail-call their concrete evaluator with the original by-value argument
 * and hidden return destination intact. Exact and Cartesian sources share the ordinary
 * original-source fallback. Invalid handles return a cleared value with EINVAL.
 * No numerical approximation, source mutation, allocation or optional instruction occurs.
 * The paired C source asserts every representation offset consumed by these entries.
 */
    .equ GAUSSIAN_TABLE_KIND, 32
    .equ GAUSSIAN_FLOAT_KIND, 11
    .text

    .p2align 4
    .globl num_normal_pdf
    .type num_normal_pdf, @function
num_normal_pdf:
    .cfi_startproc
    endbr64
    xorl %esi, %esi
    jmp .Lgaussian_dispatch
    .cfi_endproc
    .size num_normal_pdf, .-num_normal_pdf

    .p2align 4
    .globl num_normal_logpdf
    .type num_normal_logpdf, @function
num_normal_logpdf:
    .cfi_startproc
    endbr64
    movl $1, %esi
    jmp .Lgaussian_dispatch
    .cfi_endproc
    .size num_normal_logpdf, .-num_normal_logpdf

    .p2align 4
    .globl num_normal_pdfinv
    .type num_normal_pdfinv, @function
num_normal_pdfinv:
    .cfi_startproc
    endbr64
    movl $2, %esi
    jmp .Lgaussian_dispatch
    .cfi_endproc
    .size num_normal_pdfinv, .-num_normal_pdfinv

    .p2align 4
    .globl num_normal_logpdfinv
    .type num_normal_logpdfinv, @function
num_normal_logpdfinv:
    .cfi_startproc
    endbr64
    movl $3, %esi
    jmp .Lgaussian_dispatch
    .cfi_endproc
    .size num_normal_logpdfinv, .-num_normal_logpdfinv

    .p2align 4
    .globl num_normal_cdf
    .type num_normal_cdf, @function
num_normal_cdf:
    .cfi_startproc
    endbr64
    movl $4, %esi
    jmp .Lgaussian_dispatch
    .cfi_endproc
    .size num_normal_cdf, .-num_normal_cdf

    .p2align 4
    .type .Lgaussian_dispatch, @function
.Lgaussian_dispatch:
    .cfi_startproc
    movq 24(%rsp), %rax
    testq %rax, %rax
    jz .Lgaussian_invalid
    cmpl $GAUSSIAN_FLOAT_KIND, GAUSSIAN_TABLE_KIND(%rax)
    jne num_normal_fallback
    jmp num_float_normal
.Lgaussian_invalid:
    pushq %rbx
    .cfi_def_cfa_offset 16
    .cfi_offset %rbx, -16
    movq %rdi, %rbx
    call __errno_location@PLT
    movl $22, (%rax)
    pxor %xmm0, %xmm0
    movq $0, 16(%rbx)
    movups %xmm0, (%rbx)
    movq %rbx, %rax
    popq %rbx
    .cfi_def_cfa_offset 8
    .cfi_restore %rbx
    ret
    .cfi_endproc
    .size .Lgaussian_dispatch, .-.Lgaussian_dispatch

    .section .note.GNU-stack,"",@progbits
