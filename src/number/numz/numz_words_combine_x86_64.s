/**
 * @file numz_words_combine_x86_64.s
 * @brief Baseline native fused sums, differences and exact halving combinations.
 *
 * A pending quotient word holds the preceding arithmetic carry in its top bit.
 * Doubling it restores that carry; reverse one-bit rotations then join four
 * captured original words before any aliased destination is overwritten. Exact
 * input/output aliases are supported; partial overlaps are not. Zero-length
 * calls permit NULL spans. No allocation, optional ISA, numerical owner layout
 * or assembly macros are used. SysV: output RDI, left RSI, right RDX, count RCX.
 * Halving returns parity; subtraction also returns twice its unsigned borrow.
 * The butterfly instead takes left RDI, right RSI, difference RDX and count RCX;
 * it writes the sum to left and returns addition carry plus twice subtraction borrow.
 * In-place doubled subtraction instead takes value RDI, right RSI and count RDX,
 * returning the outgoing doubling carry plus subtraction borrow without a shifted copy.
 */
.text

.p2align 4
.hidden numz_words_add_halve
.globl numz_words_add_halve
.type numz_words_add_halve, @function
numz_words_add_halve:
    .cfi_startproc
    endbr64
    xorl %eax, %eax
    testq %rcx, %rcx
    jz .Ladd_halve_empty
    pushq %r12
    .cfi_adjust_cfa_offset 8
    .cfi_offset %r12, -16
    movq (%rsi), %r12
    addq (%rdx), %r12
    rcrq $1, %r12
    adcl %eax, %eax
    leaq 8(%rsi), %rsi
    leaq 8(%rdx), %rdx
    decq %rcx
    cmpq $4, %rcx
    jb .Ladd_halve_tail
.p2align 4
.Ladd_halve_four:
    movq 0(%rsi), %r8
    movq 8(%rsi), %r9
    movq 16(%rsi), %r10
    movq 24(%rsi), %r11
    addq %r12, %r12
    adcq 0(%rdx), %r8
    adcq 8(%rdx), %r9
    adcq 16(%rdx), %r10
    adcq 24(%rdx), %r11
    rcrq $1, %r11
    rcrq $1, %r10
    rcrq $1, %r9
    rcrq $1, %r8
    rcrq $1, %r12
    movq %r12, 0(%rdi)
    movq %r8, 8(%rdi)
    movq %r9, 16(%rdi)
    movq %r10, 24(%rdi)
    movq %r11, %r12
    leaq 32(%rsi), %rsi
    leaq 32(%rdx), %rdx
    leaq 32(%rdi), %rdi
    subq $4, %rcx
    cmpq $4, %rcx
    jae .Ladd_halve_four
.Ladd_halve_tail:
    testq %rcx, %rcx
    jz .Ladd_halve_last
.Ladd_halve_one:
    movq (%rsi), %r8
    addq %r12, %r12
    adcq (%rdx), %r8
    rcrq $1, %r8
    rcrq $1, %r12
    movq %r12, (%rdi)
    movq %r8, %r12
    leaq 8(%rsi), %rsi
    leaq 8(%rdx), %rdx
    leaq 8(%rdi), %rdi
    decq %rcx
    jnz .Ladd_halve_one
.Ladd_halve_last:
    movq %r12, (%rdi)
    popq %r12
    .cfi_restore %r12
    .cfi_adjust_cfa_offset -8
.Ladd_halve_empty:
    ret
    .cfi_endproc
.size numz_words_add_halve, .-numz_words_add_halve

.p2align 4
.hidden numz_words_sub_halve
.globl numz_words_sub_halve
.type numz_words_sub_halve, @function
numz_words_sub_halve:
    .cfi_startproc
    endbr64
    xorl %eax, %eax
    testq %rcx, %rcx
    jz .Lsub_halve_empty
    pushq %r12
    .cfi_adjust_cfa_offset 8
    .cfi_offset %r12, -16
    movq (%rsi), %r12
    subq (%rdx), %r12
    rcrq $1, %r12
    adcl %eax, %eax
    leaq 8(%rsi), %rsi
    leaq 8(%rdx), %rdx
    decq %rcx
    cmpq $4, %rcx
    jb .Lsub_halve_tail
.p2align 4
.Lsub_halve_four:
    movq 0(%rsi), %r8
    movq 8(%rsi), %r9
    movq 16(%rsi), %r10
    movq 24(%rsi), %r11
    addq %r12, %r12
    sbbq 0(%rdx), %r8
    sbbq 8(%rdx), %r9
    sbbq 16(%rdx), %r10
    sbbq 24(%rdx), %r11
    rcrq $1, %r11
    rcrq $1, %r10
    rcrq $1, %r9
    rcrq $1, %r8
    rcrq $1, %r12
    movq %r12, 0(%rdi)
    movq %r8, 8(%rdi)
    movq %r9, 16(%rdi)
    movq %r10, 24(%rdi)
    movq %r11, %r12
    leaq 32(%rsi), %rsi
    leaq 32(%rdx), %rdx
    leaq 32(%rdi), %rdi
    subq $4, %rcx
    cmpq $4, %rcx
    jae .Lsub_halve_four
.Lsub_halve_tail:
    testq %rcx, %rcx
    jz .Lsub_halve_last
.Lsub_halve_one:
    movq (%rsi), %r8
    addq %r12, %r12
    sbbq (%rdx), %r8
    rcrq $1, %r8
    rcrq $1, %r12
    movq %r12, (%rdi)
    movq %r8, %r12
    leaq 8(%rsi), %rsi
    leaq 8(%rdx), %rdx
    leaq 8(%rdi), %rdi
    decq %rcx
    jnz .Lsub_halve_one
.Lsub_halve_last:
    btrq $63, %r12
    setc %r8b
    movzbl %r8b, %r8d
    leal (%rax,%r8,2), %eax
    movq %r12, (%rdi)
    popq %r12
    .cfi_restore %r12
    .cfi_adjust_cfa_offset -8
.Lsub_halve_empty:
    ret
    .cfi_endproc
.size numz_words_sub_halve, .-numz_words_sub_halve

/* Capture each four-word sum before any difference aliases its right input.
 * The independent carry/borrow bits live in saved low bytes between packets;
 * every original left/right pair is consumed before either output is published. */
.p2align 4
.hidden numz_words_butterfly
.globl numz_words_butterfly
.type numz_words_butterfly, @function
numz_words_butterfly:
    .cfi_startproc
    endbr64
    xorl %eax, %eax
    testq %rcx, %rcx
    jz .Lbutterfly_empty
    pushq %r12
    .cfi_adjust_cfa_offset 8
    .cfi_offset %r12, -16
    pushq %r13
    .cfi_adjust_cfa_offset 8
    .cfi_offset %r13, -24
    xorl %r12d, %r12d
    xorl %r13d, %r13d
    cmpq $4, %rcx
    jb .Lbutterfly_tail
.p2align 4
.Lbutterfly_four:
    movq 0(%rdi), %r8
    movq 8(%rdi), %r9
    movq 16(%rdi), %r10
    movq 24(%rdi), %r11
    btq $0, %r12
    adcq 0(%rsi), %r8
    adcq 8(%rsi), %r9
    adcq 16(%rsi), %r10
    adcq 24(%rsi), %r11
    setc %r12b
    btq $0, %r13
    movq 0(%rdi), %rax
    sbbq 0(%rsi), %rax
    movq %rax, 0(%rdx)
    movq 8(%rdi), %rax
    sbbq 8(%rsi), %rax
    movq %rax, 8(%rdx)
    movq 16(%rdi), %rax
    sbbq 16(%rsi), %rax
    movq %rax, 16(%rdx)
    movq 24(%rdi), %rax
    sbbq 24(%rsi), %rax
    movq %rax, 24(%rdx)
    setc %r13b
    movq %r8, 0(%rdi)
    movq %r9, 8(%rdi)
    movq %r10, 16(%rdi)
    movq %r11, 24(%rdi)
    leaq 32(%rdi), %rdi
    leaq 32(%rsi), %rsi
    leaq 32(%rdx), %rdx
    subq $4, %rcx
    cmpq $4, %rcx
    jae .Lbutterfly_four
.Lbutterfly_tail:
    testq %rcx, %rcx
    jz .Lbutterfly_done
.Lbutterfly_one:
    movq (%rdi), %r8
    movq (%rsi), %r9
    btq $0, %r12
    adcq %r9, %r8
    setc %r12b
    movq (%rdi), %rax
    btq $0, %r13
    sbbq %r9, %rax
    setc %r13b
    movq %r8, (%rdi)
    movq %rax, (%rdx)
    leaq 8(%rdi), %rdi
    leaq 8(%rsi), %rsi
    leaq 8(%rdx), %rdx
    decq %rcx
    jnz .Lbutterfly_one
.Lbutterfly_done:
    movzbl %r12b, %eax
    movzbl %r13b, %r8d
    leal (%rax,%r8,2), %eax
    popq %r13
    .cfi_restore %r13
    .cfi_adjust_cfa_offset -8
    popq %r12
    .cfi_restore %r12
    .cfi_adjust_cfa_offset -8
.Lbutterfly_empty:
    ret
    .cfi_endproc
.size numz_words_butterfly, .-numz_words_butterfly
.section .note.GNU-stack,"",@progbits

/* Keep the doubling carry and subtraction borrow independent between packets.
 * SysV: inplace value RDI, borrowed right RSI, fixed count RDX. */
.text
.p2align 4
.hidden numz_words_sub_twice
.globl numz_words_sub_twice
.type numz_words_sub_twice, @function
numz_words_sub_twice:
    .cfi_startproc
    endbr64
    xorl %eax, %eax
    testq %rdx, %rdx
    jz .Lsub_twice_empty
    pushq %r12
    .cfi_adjust_cfa_offset 8
    .cfi_offset %r12, -16
    xorl %r12d, %r12d
    cmpq $4, %rdx
    jb .Lsub_twice_tail
.p2align 4
.Lsub_twice_four:
    movq 0(%rsi), %r8
    movq 8(%rsi), %r9
    movq 16(%rsi), %r10
    movq 24(%rsi), %r11
    addq %rax, %rax
    adcq %r8, %r8
    adcq %r9, %r9
    adcq %r10, %r10
    adcq %r11, %r11
    sbbq %rax, %rax
    addq %r12, %r12
    sbbq %r8, 0(%rdi)
    sbbq %r9, 8(%rdi)
    sbbq %r10, 16(%rdi)
    sbbq %r11, 24(%rdi)
    sbbq %r12, %r12
    leaq 32(%rsi), %rsi
    leaq 32(%rdi), %rdi
    subq $4, %rdx
    cmpq $4, %rdx
    jae .Lsub_twice_four
.Lsub_twice_tail:
    testq %rdx, %rdx
    jz .Lsub_twice_return
.Lsub_twice_one:
    movq (%rsi), %r8
    addq %rax, %rax
    adcq %r8, %r8
    sbbq %rax, %rax
    addq %r12, %r12
    sbbq %r8, (%rdi)
    sbbq %r12, %r12
    leaq 8(%rsi), %rsi
    leaq 8(%rdi), %rdi
    decq %rdx
    jnz .Lsub_twice_one
.Lsub_twice_return:
    addq %r12, %rax
    negq %rax
    popq %r12
    .cfi_restore %r12
    .cfi_adjust_cfa_offset -8
.Lsub_twice_empty:
    ret
    .cfi_endproc
.size numz_words_sub_twice, .-numz_words_sub_twice

/* Double each original output packet before the independent subtraction chain. */
.p2align 4
.hidden numz_words_twice_sub
.globl numz_words_twice_sub
.type numz_words_twice_sub, @function
numz_words_twice_sub:
    .cfi_startproc
    endbr64
    xorl %eax, %eax
    testq %rdx, %rdx
    jz .Ltwice_sub_empty
    pushq %r12
    .cfi_adjust_cfa_offset 8
    .cfi_offset %r12, -16
    xorl %r12d, %r12d
    cmpq $4, %rdx
    jb .Ltwice_sub_tail
.p2align 4
.Ltwice_sub_four:
    movq 0(%rdi), %r8
    movq 8(%rdi), %r9
    movq 16(%rdi), %r10
    movq 24(%rdi), %r11
    addq %rax, %rax
    adcq %r8, %r8
    adcq %r9, %r9
    adcq %r10, %r10
    adcq %r11, %r11
    sbbq %rax, %rax
    addq %r12, %r12
    sbbq 0(%rsi), %r8
    sbbq 8(%rsi), %r9
    sbbq 16(%rsi), %r10
    sbbq 24(%rsi), %r11
    sbbq %r12, %r12
    movq %r8, 0(%rdi)
    movq %r9, 8(%rdi)
    movq %r10, 16(%rdi)
    movq %r11, 24(%rdi)
    leaq 32(%rsi), %rsi
    leaq 32(%rdi), %rdi
    subq $4, %rdx
    cmpq $4, %rdx
    jae .Ltwice_sub_four
.Ltwice_sub_tail:
    testq %rdx, %rdx
    jz .Ltwice_sub_return
.Ltwice_sub_one:
    movq (%rdi), %r8
    addq %rax, %rax
    adcq %r8, %r8
    sbbq %rax, %rax
    addq %r12, %r12
    sbbq (%rsi), %r8
    sbbq %r12, %r12
    movq %r8, (%rdi)
    leaq 8(%rsi), %rsi
    leaq 8(%rdi), %rdi
    decq %rdx
    jnz .Ltwice_sub_one
.Ltwice_sub_return:
    subq %r12, %rax
    negq %rax
    popq %r12
    .cfi_restore %r12
    .cfi_adjust_cfa_offset -8
.Ltwice_sub_empty:
    ret
    .cfi_endproc
.size numz_words_twice_sub, .-numz_words_twice_sub
.section .note.GNU-stack,"",@progbits
