/**
 * @file numz_multiply_basecase_x86_64.s
 * @brief Baseline native multiword products with two independent row carries.
 *
 * This private whole-function kernel is selected by the native word dispatcher
 * for disjoint magnitudes whose shorter input has at least seven words. The
 * first multiplier pair initialises even-length outputs through the existing
 * two-word kernel; odd lengths begin with one word. Each subsequent pair keeps one
 * carry per row and retains the pending second-row output in a register. This
 * avoids storing and reloading that intermediate without coupling both carry
 * chains into a single three-word accumulator. A final unpaired row uses the
 * same exact unsigned multiply/add recurrence. No optional ISA, scratch buffer,
 * allocation, external numerical implementation or assembly macro is required.
 *
 * System V arguments: output RDI, left RSI, left count RDX, right RCX, right
 * count R8. Both inputs are unchanged and must be disjoint from the complete
 * output span; equal inputs are permitted. The return is the most-significant
 * output word. All callee-saved registers and unwind information are preserved.
 * A controlled upper-product entry omits only the bounded lower triangle and retains each
 * boundary product's high word. Its two-product schedule starts the next multiplication before
 * consuming the preceding carry. The enclosure is shared with the independent portable kernel.
 */
.text
.p2align 4
.hidden numz_words_mul_basecase
.globl numz_words_mul_basecase
.type numz_words_mul_basecase, @function
numz_words_mul_basecase:
    .cfi_startproc
    endbr64
    testq %rdx, %rdx
    jz .Lpair_empty
    testq %r8, %r8
    jz .Lpair_empty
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
    leaq (%rdi,%rdx,8), %rbx
    leaq -8(%rbx,%r8,8), %rbx
    movq %rdx, %r9
    testb $1, %r8b
    jz .Lpair_initial_two
    leaq -1(%rdx), %rbp
    andq $-4, %rbp
    movq (%rcx), %r14
    xorl %r10d, %r10d
    xorl %r11d, %r11d
.p2align 4
.Lpair_first:
    movq (%rsi,%r10,8), %rax
    mulq %r14
    addq %r11, %rax
    adcq $0, %rdx
    movq %rax, (%rdi,%r10,8)
    movq %rdx, %r11
    incq %r10
    cmpq %r9, %r10
    jb .Lpair_first
    movq %r11, (%rdi,%r9,8)
    addq $8, %rcx
    addq $8, %rdi
    decq %r8
    jz .Lpair_done
    cmpq $2, %r8
    jb .Lpair_single
.Lpair_outer:
    leaq -1(%r9), %rbp
    andq $-4, %rbp
    movq (%rcx), %r14
    movq 8(%rcx), %r15
    xorl %r10d, %r10d
    xorl %r11d, %r11d
    movq (%rdi), %r13
    xorl %r12d, %r12d
    testq %rbp, %rbp
    jz .Lpair_tail
.p2align 4
.Lpair_four:
    movq 0(%rsi,%r10,8), %rax
    mulq %r14
    addq %r13, %rax
    adcq $0, %rdx
    addq %r11, %rax
    adcq $0, %rdx
    movq %rdx, %r11
    movq %rax, 0(%rdi,%r10,8)
    movq 0(%rsi,%r10,8), %rax
    mulq %r15
    addq 8(%rdi,%r10,8), %rax
    adcq $0, %rdx
    addq %r12, %rax
    adcq $0, %rdx
    movq %rax, %r13
    movq %rdx, %r12
    movq 8(%rsi,%r10,8), %rax
    mulq %r14
    addq %r13, %rax
    adcq $0, %rdx
    addq %r11, %rax
    adcq $0, %rdx
    movq %rdx, %r11
    movq %rax, 8(%rdi,%r10,8)
    movq 8(%rsi,%r10,8), %rax
    mulq %r15
    addq 16(%rdi,%r10,8), %rax
    adcq $0, %rdx
    addq %r12, %rax
    adcq $0, %rdx
    movq %rax, %r13
    movq %rdx, %r12
    movq 16(%rsi,%r10,8), %rax
    mulq %r14
    addq %r13, %rax
    adcq $0, %rdx
    addq %r11, %rax
    adcq $0, %rdx
    movq %rdx, %r11
    movq %rax, 16(%rdi,%r10,8)
    movq 16(%rsi,%r10,8), %rax
    mulq %r15
    addq 24(%rdi,%r10,8), %rax
    adcq $0, %rdx
    addq %r12, %rax
    adcq $0, %rdx
    movq %rax, %r13
    movq %rdx, %r12
    movq 24(%rsi,%r10,8), %rax
    mulq %r14
    addq %r13, %rax
    adcq $0, %rdx
    addq %r11, %rax
    adcq $0, %rdx
    movq %rdx, %r11
    movq %rax, 24(%rdi,%r10,8)
    movq 24(%rsi,%r10,8), %rax
    mulq %r15
    addq 32(%rdi,%r10,8), %rax
    adcq $0, %rdx
    addq %r12, %rax
    adcq $0, %rdx
    movq %rax, %r13
    movq %rdx, %r12
    addq $4, %r10
    cmpq %rbp, %r10
    jb .Lpair_four
.Lpair_tail:
    leaq -1(%r9), %rbp
    cmpq %rbp, %r10
    jae .Lpair_last
.Lpair_one:
    movq 0(%rsi,%r10,8), %rax
    mulq %r14
    addq %r13, %rax
    adcq $0, %rdx
    addq %r11, %rax
    adcq $0, %rdx
    movq %rdx, %r11
    movq %rax, 0(%rdi,%r10,8)
    movq 0(%rsi,%r10,8), %rax
    mulq %r15
    addq 8(%rdi,%r10,8), %rax
    adcq $0, %rdx
    addq %r12, %rax
    adcq $0, %rdx
    movq %rax, %r13
    movq %rdx, %r12
    incq %r10
    cmpq %rbp, %r10
    jb .Lpair_one
.Lpair_last:
    movq 0(%rsi,%r10,8), %rax
    mulq %r14
    addq %r13, %rax
    adcq $0, %rdx
    addq %r11, %rax
    adcq $0, %rdx
    movq %rdx, %r11
    movq %rax, 0(%rdi,%r10,8)
    movq 0(%rsi,%r10,8), %rax
    mulq %r15
    addq %r12, %rax
    adcq $0, %rdx
    movq %rax, %r13
    movq %rdx, %r12
    addq %r11, %r13
    adcq $0, %r12
    movq %r13, (%rdi,%r9,8)
    movq %r12, 8(%rdi,%r9,8)
    addq $16, %rcx
    addq $16, %rdi
    subq $2, %r8
    cmpq $2, %r8
    jae .Lpair_outer
    testq %r8, %r8
    jz .Lpair_done
.Lpair_single:
    movq (%rcx), %r14
    xorl %r10d, %r10d
    xorl %r11d, %r11d
.p2align 4
.Lpair_single_word:
    movq (%rsi,%r10,8), %rax
    mulq %r14
    addq (%rdi,%r10,8), %rax
    adcq $0, %rdx
    addq %r11, %rax
    adcq $0, %rdx
    movq %rax, (%rdi,%r10,8)
    movq %rdx, %r11
    incq %r10
    cmpq %r9, %r10
    jb .Lpair_single_word
    movq %r11, (%rdi,%r9,8)
.Lpair_done:
    .cfi_remember_state
    movq (%rbx), %rax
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
.Lpair_empty:
    xorl %eax, %eax
    ret
/* Even row counts start with the existing exact two-word multiplier kernel.
 * The remaining rows then stay paired, avoiding a final single-row pass.
 * Retained argument registers are restored before entering the ordinary pair
 * loop; the nested kernel never reaches this entry with a two-word input. */
.Lpair_initial_two:
    .cfi_restore_state
    movq %r9, %rbp
    movq %rsi, %r12
    movq %rdi, %r13
    movq %rcx, %r14
    movq %r8, %r15
    movl $2, %r8d
    subq $8, %rsp
    .cfi_adjust_cfa_offset 8
    call numz_words_mul
    addq $8, %rsp
    .cfi_adjust_cfa_offset -8
    movq %rbp, %r9
    movq %r12, %rsi
    leaq 16(%r13), %rdi
    leaq 16(%r14), %rcx
    leaq -2(%r15), %r8
    testq %r8, %r8
    jnz .Lpair_outer
    jmp .Lpair_done
    .cfi_endproc
.size numz_words_mul_basecase, .-numz_words_mul_basecase
/* The first row initialises words zero and one. Each later row consumes only already initialised
 * words before publishing its new carry, so no preliminary output-span clearing is necessary. */
.p2align 4
.hidden num_integer_product_upper_words
.globl num_integer_product_upper_words
.type num_integer_product_upper_words, @function
num_integer_product_upper_words:
    .cfi_startproc
    endbr64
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
    movq %rdi, %rbx
    movq %rsi, %r12
    leaq -8(%rdx,%rcx,8), %rbp
    movq %rcx, %r14
    movl $8, %r13d
    movq $0, (%rbx)
.Lupper_product_row:
    movq (%r12), %r10
    xorl %r11d, %r11d
    cmpq $1, %r14
    je .Lupper_product_boundary_ready
    movq -8(%rbp), %rax
    mulq %r10
    movq %rdx, %r11
.Lupper_product_boundary_ready:
    movq %r13, %rdi
    andq $-16, %rdi
    xorl %r8d, %r8d
    testq %rdi, %rdi
    jz .Lupper_product_tail
.p2align 4
.Lupper_product_pair:
    movq (%rbp,%r8), %rax
    mulq %r10
    movq %rax, %r9
    movq %rdx, %rcx
    movq 8(%rbp,%r8), %rax
    mulq %r10
    addq %r11, %r9
    adcq $0, %rcx
    addq (%rbx,%r8), %r9
    adcq $0, %rcx
    movq %r9, (%rbx,%r8)
    addq %rcx, %rax
    adcq $0, %rdx
    addq 8(%rbx,%r8), %rax
    adcq $0, %rdx
    movq %rax, 8(%rbx,%r8)
    movq %rdx, %r11
    addq $16, %r8
    cmpq %rdi, %r8
    jb .Lupper_product_pair
.Lupper_product_tail:
    testb $8, %r13b
    jz .Lupper_product_carry
    movq (%rbp,%r8), %rax
    mulq %r10
    addq %r11, %rax
    adcq $0, %rdx
    addq (%rbx,%r8), %rax
    adcq $0, %rdx
    movq %rax, (%rbx,%r8)
    movq %rdx, %r11
.Lupper_product_carry:
    movq %r11, (%rbx,%r13)
    addq $8, %r13
    addq $8, %r12
    subq $8, %rbp
    decq %r14
    jnz .Lupper_product_row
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
    .cfi_endproc
.size num_integer_product_upper_words, .-num_integer_product_upper_words
.section .note.GNU-stack,"",@progbits
