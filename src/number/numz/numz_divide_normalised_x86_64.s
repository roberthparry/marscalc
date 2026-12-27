/*
 * @file numz_divide_normalised_x86_64.s
 * @brief Complete baseline SysV normalised long-division loop with native carry and borrow propagation.
 *
 * An exact two-word-divisor reciprocal supports multiply-based estimates for
 * longer quotients; short quotients use hardware division. The exact residual
 * of the three-word/two-word prefix is reused while a four-word-unrolled
 * multiply/subtract loop consumes only lower divisor words. Products are issued
 * ahead of their dependent subtraction, folding the borrow into the next pair
 * with three arithmetic instructions per word. Equal high prefixes use the full
 * subtraction; an underflow adds one divisor back. No inline assembly, macros,
 * optional instructions, allocation or calls are used by these baseline entries. A separate streaming
 * two-word-divisor entry normalises unread input directly in registers, allowing
 * descending quotient publication without scratch copies. Contracts are private
 * to numz_divide.h.
 * Preparation is recorded separately from the reciprocal: zero is a valid
 * inverse digit. Complete two-word all-ones divisors fold B^2 directly into one.
 * Short shifted spans prepare a reciprocal only when the significant leading
 * carry supplies enough quotient work to amortise it; zero shifts read directly.
 * A zero low prefix contributes neither a product nor an initial borrow. Its
 * bounded length is proved once and shared by every quotient digit and add-back.
 * With B=2^64 and D=d1*B+d0, m=floor((B^3-1)/D)-B. For N<D*B,
 * q=h+high(h*m+middle) is a lower estimate with bounded deficit. The low reciprocal
 * product supplies the carry witness for a centred estimate's two-word residual;
 * one masked add-back and one final comparison certify the exact quotient. The initial inverse
 * for d1 is refined by checking the complete product against B^3-1.
 * A controlled bounded-quotient entry shares the prefix arithmetic but omits proved low products.
 * Its loader-selected BMI2 variant alternates product registers to avoid redundant moves; processors
 * without BMI2 retain the baseline loop. Both variants keep the same complete error bound.
 * Large bounded inputs tail-dispatch to the owning C recursive plan before creating a native frame.
 * An independently admitted BMI2/ADX entry separates short product carries from subtraction borrows.
 * A public-length jump table enters the complete one-to-eight-word update without a flag-clobbering loop;
 * wider updates retain BMI2, and older processors retain the independent baseline.
 * Short BMI2 updates also use a bounded one-to-eight-word table. Alternating product registers
 * keep the quotient live and eliminate loop control; odd entry thunks initialise only their
 * required register pair. Read-only relative offsets select local labels after complete length admission.
 */
.text
.p2align 4
.hidden numz_divide_normalised_x86_64
.globl numz_divide_normalised_x86_64
.type numz_divide_normalised_x86_64, @function
numz_divide_normalised_x86_64:
    .cfi_startproc
    endbr64
    xorl %r9d, %r9d
    jmp .Lnormalised_entry
.hidden numz_divide_normalised_bmi2
.globl numz_divide_normalised_bmi2
.type numz_divide_normalised_bmi2, @function
numz_divide_normalised_bmi2:
    endbr64
    movl $1, %r9d
    jmp .Lnormalised_entry
.hidden numz_divide_normalised_adx
.globl numz_divide_normalised_adx
.type numz_divide_normalised_adx, @function
numz_divide_normalised_adx:
    endbr64
    movl $2, %r9d
.Lnormalised_entry:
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
    subq $40, %rsp
    .cfi_adjust_cfa_offset 40
    movq %rdi, (%rsp)
    movq %r9, 24(%rsp)
    movq $0, 8(%rsp)
    movq $0, 16(%rsp)
    movq %rcx, %r14
    movq %r8, %r15
    movq -8(%rcx,%r8,8), %rbx
    movq -16(%rcx,%r8,8), %rbp
    subq %r8, %rdx
    leaq (%rdi,%rdx,8), %r12
    leaq (%rsi,%rdx,8), %r13
    xorl %edi, %edi
    leaq -2(%r15), %r8
    testq %r8, %r8
    jz .Lnormalised_prefix_ready
.Lnormalised_zero_prefix:
    cmpq $0, (%r14,%rdi,8)
    jne .Lnormalised_prefix_ready
    incq %rdi
    cmpq %r8, %rdi
    jb .Lnormalised_zero_prefix
.Lnormalised_prefix_ready:
    movq %rdi, 32(%rsp)
    movq (%r13,%r15,8), %rdi
    cmpq $3, %rdx
    jb .Lnormalised_estimate
    movq %rbx, %rdx
    notq %rdx
    movq $-1, %rax
    divq %rbx
    movq %rax, %r8
    /* Refine floor((B^2-1)/d1)-B to floor((B^3-1)/(d1*B+d0))-B.
     * The full three-word product exceeds B^3-1 exactly when its top addition carries. */
.Lnormalised_inverse:
    movq %r8, %rax
    mulq %rbp
    movq %rdx, %rcx
    movq %r8, %rax
    mulq %rbx
    addq %rbp, %rax
    adcq $0, %rdx
    addq %rcx, %rax
    adcq $0, %rdx
    addq %rbx, %rdx
    jnc .Lnormalised_inverse_ready
    decq %r8
    jmp .Lnormalised_inverse
.Lnormalised_inverse_ready:
    movq %r8, 8(%rsp)
    movq $1, 16(%rsp)
.Lnormalised_estimate:
    movq %rdi, %rdx
    movq -8(%r13,%r15,8), %rax
    testq %rdx, %rdx
    jnz .Lnormalised_nonzero
    cmpq %rbx, %rax
    jae .Lnormalised_nonzero
    movq %rax, %rdi
    xorl %r10d, %r10d
    jmp .Lnormalised_publish
.Lnormalised_nonzero:
    cmpq %rbx, %rdx
    je .Lnormalised_maximum
    cmpq $0, 16(%rsp)
    je .Lnormalised_hardware
    movq %rdx, %r11
    movq %rax, %r9
    movq %rdx, %rax
    mulq 8(%rsp)
    addq %r9, %rax
    adcq $0, %rdx
    leaq (%rdx,%r11), %r10
    movq %rax, %r8
    /* For the centred quotient Q+1, form the residual modulo B^2. Comparing
     * its high word with low(h*m+middle) determines the reciprocal carry.
     * This avoids computing the unused high half of Q*d1. The possible
     * quotient wrap is retained until the masked add-back restores it. */
    movq %r10, %rsi
    imulq %rbx, %rsi
    movq %r9, %rdi
    subq %rsi, %rdi
    movq -16(%r13,%r15,8), %rcx
    subq %rbp, %rcx
    sbbq %rbx, %rdi
    movq %r10, %rax
    mulq %rbp
    subq %rax, %rcx
    sbbq %rdx, %rdi
    incq %r10
    cmpq %r8, %rdi
    sbbq %r11, %r11
    notq %r11
    addq %r11, %r10
    movq %rbp, %rax
    andq %r11, %rax
    andq %rbx, %r11
    addq %rax, %rcx
    adcq %r11, %rdi
    cmpq %rbx, %rdi
    jb .Lnormalised_reciprocal_ready
    ja .Lnormalised_reciprocal_increase
    cmpq %rbp, %rcx
    jb .Lnormalised_reciprocal_ready
.Lnormalised_reciprocal_increase:
    subq %rbp, %rcx
    sbbq %rbx, %rdi
    incq %r10
.Lnormalised_reciprocal_ready:
    movq %rcx, -16(%r13,%r15,8)
    leaq -2(%r15), %r9
    jmp .Lnormalised_subtract_setup
.Lnormalised_hardware:
    divq %rbx
    movq %rax, %r10
    movq %rdx, %r9
.Lnormalised_correct:
    movq %r10, %rax
    mulq %rbp
    cmpq %r9, %rdx
    jb .Lnormalised_partial_ready
    ja .Lnormalised_decrease
    cmpq -16(%r13,%r15,8), %rax
    jbe .Lnormalised_partial_ready
.Lnormalised_decrease:
    decq %r10
    addq %rbx, %r9
    jnc .Lnormalised_correct
    jmp .Lnormalised_partial_calculate
.Lnormalised_maximum:
    movq $-1, %r10
    cmpq %rbp, %rax
    je .Lnormalised_full_subtract
    movq %rax, %r9
    addq %rbx, %r9
    jnc .Lnormalised_correct
.Lnormalised_partial_calculate:
    movq %r10, %rax
    mulq %rbp
.Lnormalised_partial_ready:
    movq -16(%r13,%r15,8), %rcx
    subq %rax, %rcx
    sbbq %rdx, %r9
    movq %rcx, -16(%r13,%r15,8)
    movq %r9, %rdi
    leaq -2(%r15), %r9
    jmp .Lnormalised_subtract_setup
.Lnormalised_full_subtract:
    movq %rdi, (%r13,%r15,8)
    movq %r15, %r9
.Lnormalised_subtract_setup:
    xorl %r8d, %r8d
    movq 32(%rsp), %rcx
    movq %r9, %r11
    subq %rcx, %r11
    jz .Lnormalised_top
    cmpq $2, 24(%rsp)
    jne .Lnormalised_non_adx
    cmpq $8, %r11
    jbe .Lnormalised_adx_subtract
.Lnormalised_non_adx:
    cmpq $0, 24(%rsp)
    jne .Lnormalised_bmi2_subtract
    movq %r10, %rax
    mulq (%r14,%rcx,8)
    movq %rax, %r8
    movq %rdx, %rsi
    decq %r11
    shrq $2, %r11
    jz .Lnormalised_tail_setup
.p2align 4
.Lnormalised_four:
    movq %r10, %rax
    mulq 8(%r14,%rcx,8)
    subq %r8, (%r13,%rcx,8)
    adcq %rsi, %rax
    adcq $0, %rdx
    movq %rax, %r8
    movq %rdx, %rsi
    movq %r10, %rax
    mulq 16(%r14,%rcx,8)
    subq %r8, 8(%r13,%rcx,8)
    adcq %rsi, %rax
    adcq $0, %rdx
    movq %rax, %r8
    movq %rdx, %rsi
    movq %r10, %rax
    mulq 24(%r14,%rcx,8)
    subq %r8, 16(%r13,%rcx,8)
    adcq %rsi, %rax
    adcq $0, %rdx
    movq %rax, %r8
    movq %rdx, %rsi
    movq %r10, %rax
    mulq 32(%r14,%rcx,8)
    subq %r8, 24(%r13,%rcx,8)
    adcq %rsi, %rax
    adcq $0, %rdx
    movq %rax, %r8
    movq %rdx, %rsi
    addq $4, %rcx
    decq %r11
    jnz .Lnormalised_four
.Lnormalised_tail_setup:
    movq %r9, %r11
    subq %rcx, %r11
    decq %r11
    jz .Lnormalised_last
.Lnormalised_tail:
    movq %r10, %rax
    mulq 8(%r14,%rcx,8)
    subq %r8, (%r13,%rcx,8)
    adcq %rsi, %rax
    adcq $0, %rdx
    movq %rax, %r8
    movq %rdx, %rsi
    incq %rcx
    decq %r11
    jnz .Lnormalised_tail
.Lnormalised_last:
    subq %r8, (%r13,%rcx,8)
    movq %rsi, %r8
    adcq $0, %r8
    jmp .Lnormalised_top
.Lnormalised_adx_subtract:
    movq %r10, %rdx
    mulxq (%r14,%rcx,8), %r8, %rsi
    movq %rsi, %rax
    leaq .Lnormalised_adx_table(%rip), %r10
    movslq -4(%r10,%r11,4), %r11
    addq %r10, %r11
    xorl %r10d, %r10d
    stc
    jmp *%r11
.Lnormalised_adx_eight:
    endbr64
    notq %r8
    adcxq (%r13,%rcx,8), %r8
    movq %r8, (%r13,%rcx,8)
    leaq 1(%rcx), %rcx
    mulxq (%r14,%rcx,8), %r8, %rsi
    adoxq %rax, %r8
.Lnormalised_adx_seven:
    endbr64
    notq %r8
    adcxq (%r13,%rcx,8), %r8
    movq %r8, (%r13,%rcx,8)
    leaq 1(%rcx), %rcx
    mulxq (%r14,%rcx,8), %r8, %rax
    adoxq %rsi, %r8
.Lnormalised_adx_six:
    endbr64
    notq %r8
    adcxq (%r13,%rcx,8), %r8
    movq %r8, (%r13,%rcx,8)
    leaq 1(%rcx), %rcx
    mulxq (%r14,%rcx,8), %r8, %rsi
    adoxq %rax, %r8
.Lnormalised_adx_five:
    endbr64
    notq %r8
    adcxq (%r13,%rcx,8), %r8
    movq %r8, (%r13,%rcx,8)
    leaq 1(%rcx), %rcx
    mulxq (%r14,%rcx,8), %r8, %rax
    adoxq %rsi, %r8
.Lnormalised_adx_four:
    endbr64
    notq %r8
    adcxq (%r13,%rcx,8), %r8
    movq %r8, (%r13,%rcx,8)
    leaq 1(%rcx), %rcx
    mulxq (%r14,%rcx,8), %r8, %rsi
    adoxq %rax, %r8
.Lnormalised_adx_three:
    endbr64
    notq %r8
    adcxq (%r13,%rcx,8), %r8
    movq %r8, (%r13,%rcx,8)
    leaq 1(%rcx), %rcx
    mulxq (%r14,%rcx,8), %r8, %rax
    adoxq %rsi, %r8
.Lnormalised_adx_two:
    endbr64
    notq %r8
    adcxq (%r13,%rcx,8), %r8
    movq %r8, (%r13,%rcx,8)
    leaq 1(%rcx), %rcx
    mulxq (%r14,%rcx,8), %r8, %rsi
    adoxq %rax, %r8
.Lnormalised_adx_one:
    endbr64
    notq %r8
    adcxq (%r13,%rcx,8), %r8
    movq %r8, (%r13,%rcx,8)
    movl $0, %r11d
    adoxq %r11, %rsi
    sbbq $-1, %rsi
    movq %rsi, %r8
    movq %rdx, %r10
    jmp .Lnormalised_top
    .pushsection .rodata
    .p2align 2
.Lnormalised_adx_table:
    .long .Lnormalised_adx_one - .Lnormalised_adx_table
    .long .Lnormalised_adx_two - .Lnormalised_adx_table
    .long .Lnormalised_adx_three - .Lnormalised_adx_table
    .long .Lnormalised_adx_four - .Lnormalised_adx_table
    .long .Lnormalised_adx_five - .Lnormalised_adx_table
    .long .Lnormalised_adx_six - .Lnormalised_adx_table
    .long .Lnormalised_adx_seven - .Lnormalised_adx_table
    .long .Lnormalised_adx_eight - .Lnormalised_adx_table
    .popsection
.Lnormalised_bmi2_subtract:
    movq %r10, %rdx
    cmpq $8, %r11
    jbe .Lnormalised_bmi2_short
    mulxq (%r14,%rcx,8), %r8, %rsi
    decq %r11
    shrq $2, %r11
    jz .Lnormalised_bmi2_tail_setup
.p2align 4
.Lnormalised_bmi2_four:
    mulxq 8(%r14,%rcx,8), %rax, %r10
    subq %r8, (%r13,%rcx,8)
    adcq %rsi, %rax
    adcq $0, %r10
    mulxq 16(%r14,%rcx,8), %r8, %rsi
    subq %rax, 8(%r13,%rcx,8)
    adcq %r10, %r8
    adcq $0, %rsi
    mulxq 24(%r14,%rcx,8), %rax, %r10
    subq %r8, 16(%r13,%rcx,8)
    adcq %rsi, %rax
    adcq $0, %r10
    mulxq 32(%r14,%rcx,8), %r8, %rsi
    subq %rax, 24(%r13,%rcx,8)
    adcq %r10, %r8
    adcq $0, %rsi
    addq $4, %rcx
    decq %r11
    jnz .Lnormalised_bmi2_four
.Lnormalised_bmi2_tail_setup:
    movq %r9, %r11
    subq %rcx, %r11
    decq %r11
    jz .Lnormalised_bmi2_last
.Lnormalised_bmi2_tail:
    mulxq 8(%r14,%rcx,8), %rax, %r10
    subq %r8, (%r13,%rcx,8)
    adcq %rsi, %rax
    adcq $0, %r10
    movq %rax, %r8
    movq %r10, %rsi
    incq %rcx
    decq %r11
    jnz .Lnormalised_bmi2_tail
.Lnormalised_bmi2_last:
    subq %r8, (%r13,%rcx,8)
    movq %rsi, %r8
    adcq $0, %r8
    movq %rdx, %r10
    jmp .Lnormalised_top
.Lnormalised_bmi2_short:
    leaq .Lnormalised_bmi2_short_table(%rip), %rax
    movslq -4(%rax,%r11,4), %r11
    addq %rax, %r11
    mulxq (%r14,%rcx,8), %r8, %rsi
    /* The caller proves a length from one through eight. Read-only relative offsets
     * select only these local labels, as in a bounded compiler-generated jump table. */
    notrack jmp *%r11
.Lnormalised_bmi2_short_eight:
    mulxq 8(%r14,%rcx,8), %rax, %r11
    subq %r8, (%r13,%rcx,8)
    adcq %rsi, %rax
    adcq $0, %r11
    leaq 1(%rcx), %rcx
.Lnormalised_bmi2_short_seven:
    mulxq 8(%r14,%rcx,8), %r8, %rsi
    subq %rax, (%r13,%rcx,8)
    adcq %r11, %r8
    adcq $0, %rsi
    leaq 1(%rcx), %rcx
.Lnormalised_bmi2_short_six:
    mulxq 8(%r14,%rcx,8), %rax, %r11
    subq %r8, (%r13,%rcx,8)
    adcq %rsi, %rax
    adcq $0, %r11
    leaq 1(%rcx), %rcx
.Lnormalised_bmi2_short_five:
    mulxq 8(%r14,%rcx,8), %r8, %rsi
    subq %rax, (%r13,%rcx,8)
    adcq %r11, %r8
    adcq $0, %rsi
    leaq 1(%rcx), %rcx
.Lnormalised_bmi2_short_four:
    mulxq 8(%r14,%rcx,8), %rax, %r11
    subq %r8, (%r13,%rcx,8)
    adcq %rsi, %rax
    adcq $0, %r11
    leaq 1(%rcx), %rcx
.Lnormalised_bmi2_short_three:
    mulxq 8(%r14,%rcx,8), %r8, %rsi
    subq %rax, (%r13,%rcx,8)
    adcq %r11, %r8
    adcq $0, %rsi
    leaq 1(%rcx), %rcx
.Lnormalised_bmi2_short_two:
    mulxq 8(%r14,%rcx,8), %rax, %r11
    subq %r8, (%r13,%rcx,8)
    adcq %rsi, %rax
    adcq $0, %r11
    leaq 1(%rcx), %rcx
.Lnormalised_bmi2_short_one:
    subq %rax, (%r13,%rcx,8)
    adcq $0, %r11
    movq %r11, %r8
    jmp .Lnormalised_top
.Lnormalised_bmi2_start_seven:
    movq %r8, %rax
    movq %rsi, %r11
    jmp .Lnormalised_bmi2_short_seven
.Lnormalised_bmi2_start_five:
    movq %r8, %rax
    movq %rsi, %r11
    jmp .Lnormalised_bmi2_short_five
.Lnormalised_bmi2_start_three:
    movq %r8, %rax
    movq %rsi, %r11
    jmp .Lnormalised_bmi2_short_three
.Lnormalised_bmi2_start_one:
    movq %r8, %rax
    movq %rsi, %r11
    jmp .Lnormalised_bmi2_short_one
    .pushsection .rodata
    .p2align 2
.Lnormalised_bmi2_short_table:
    .long .Lnormalised_bmi2_start_one - .Lnormalised_bmi2_short_table
    .long .Lnormalised_bmi2_short_two - .Lnormalised_bmi2_short_table
    .long .Lnormalised_bmi2_start_three - .Lnormalised_bmi2_short_table
    .long .Lnormalised_bmi2_short_four - .Lnormalised_bmi2_short_table
    .long .Lnormalised_bmi2_start_five - .Lnormalised_bmi2_short_table
    .long .Lnormalised_bmi2_short_six - .Lnormalised_bmi2_short_table
    .long .Lnormalised_bmi2_start_seven - .Lnormalised_bmi2_short_table
    .long .Lnormalised_bmi2_short_eight - .Lnormalised_bmi2_short_table
    .popsection
.Lnormalised_top:
    cmpq %r15, %r9
    je .Lnormalised_full_top
    subq %r8, -16(%r13,%r15,8)
    sbbq $0, %rdi
    jnc .Lnormalised_publish
    jmp .Lnormalised_restore
.Lnormalised_full_top:
    subq %r8, (%r13,%r15,8)
    movq -8(%r13,%r15,8), %rdi
    jnc .Lnormalised_publish
.Lnormalised_restore:
    movq %rdi, -8(%r13,%r15,8)
    decq %r10
    movq 32(%rsp), %rcx
    movq %r15, %rsi
    subq %rcx, %rsi
    clc
.Lnormalised_add_back:
    movq (%r14,%rcx,8), %rax
    adcq %rax, (%r13,%rcx,8)
    leaq 1(%rcx), %rcx
    decq %rsi
    jnz .Lnormalised_add_back
    movq -8(%r13,%r15,8), %rdi
.Lnormalised_publish:
    movq $0, (%r13,%r15,8)
    movq %r10, (%r12)
    cmpq (%rsp), %r12
    je .Lnormalised_done
    subq $8, %r12
    subq $8, %r13
    jmp .Lnormalised_estimate
.Lnormalised_done:
    movq %rdi, -8(%r13,%r15,8)
    addq $40, %rsp
    .cfi_adjust_cfa_offset -40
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
    .cfi_endproc
.size numz_divide_normalised_x86_64, .-numz_divide_normalised_x86_64
.size numz_divide_normalised_bmi2, .-numz_divide_normalised_bmi2
.size numz_divide_normalised_adx, .-numz_divide_normalised_adx

/* Two-word divisors keep the complete remainder in registers. Normalise each
 * unread input digit once, before its descending quotient store can alias it. */
.p2align 4
.globl numz_divide_pair_words
.type numz_divide_pair_words, @function
numz_divide_pair_words:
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
    pushq %r15
    .cfi_adjust_cfa_offset 8
    .cfi_offset %r15, -56
    subq $32, %rsp
    .cfi_adjust_cfa_offset 32
    movq %rsi, (%rsp)
    movq %rdi, %r12
    movq %rdx, %r13
    leaq -1(%rcx), %r14
    movq %r14, 8(%rsp)
    bsrq %r9, %r15
    xorq $63, %r15
    movl %r15d, %ecx
    movq %r9, %rbx
    shldq %cl, %r8, %rbx
    movq %r8, %rbp
    shlq %cl, %rbp
    movq (%r13,%r14,8), %r9
    xorl %r8d, %r8d
    testl %ecx, %ecx
    jz .Lpair_words_initialised
    movq %r9, %r8
    negb %cl
    shrq %cl, %r8
    movl %r15d, %ecx
    movq -8(%r13,%r14,8), %r11
    shldq %cl, %r11, %r9
.Lpair_words_initialised:
    /* D=B^2-c, 0<c<B: each next digit folds its high word by c, with
     * one possible correction. All other long pairs reuse the reciprocal,
     * including inputs whose initial high remainder happens to be zero. */
    cmpq $-1, %rbx
    jne .Lpair_words_reciprocal_choice
    testq %rbp, %rbp
    jz .Lpair_words_reciprocal_choice
    movq %rbp, %rdi
    negq %rdi
    orl $256, %r15d
    jmp .Lpair_words_mode_ready
.Lpair_words_reciprocal_choice:
    cmpq $7, %r14
    jae .Lpair_words_prepare_inverse
    testl %r15d, %r15d
    jz .Lpair_words_mode_ready
    testq %r8, %r8
    jz .Lpair_words_mode_ready
    cmpq $3, %r14
    jb .Lpair_words_mode_ready
.Lpair_words_prepare_inverse:
    movq %r8, 16(%rsp)
    movq %r9, 24(%rsp)
    movq %rbx, %rdx
    notq %rdx
    movq $-1, %rax
    divq %rbx
    movq %rax, %rdi
.Lpair_words_inverse:
    movq %rdi, %rax
    mulq %rbp
    movq %rdx, %rcx
    movq %rdi, %rax
    mulq %rbx
    addq %rbp, %rax
    adcq $0, %rdx
    addq %rcx, %rax
    adcq $0, %rdx
    addq %rbx, %rdx
    jnc .Lpair_words_inverse_ready
    decq %rdi
    jmp .Lpair_words_inverse
.Lpair_words_inverse_ready:
    movq 16(%rsp), %r8
    movq 24(%rsp), %r9
    /* Shift instructions use the low six bits; bit seven selects the reciprocal path. */
    orl $128, %r15d
.Lpair_words_mode_ready:
    decq %r14
    cmpq $-1, %rbx
    jne .Lpair_words_digit
    cmpq $-1, %rbp
    je .Lpair_words_radix_minus_one
.p2align 4
.Lpair_words_digit:
    movq (%r13,%r14,8), %rsi
    testl %r15d, %r15d
    jz .Lpair_words_estimate
    movl %r15d, %ecx
    testq %r14, %r14
    jz .Lpair_words_last
    movq -8(%r13,%r14,8), %r11
    shldq %cl, %r11, %rsi
    jmp .Lpair_words_estimate
.Lpair_words_last:
    shlq %cl, %rsi
.Lpair_words_estimate:
    testq %r8, %r8
    jz .Lpair_words_small
    testl $256, %r15d
    jnz .Lpair_words_near_radix
    cmpq %rbx, %r8
    je .Lpair_words_maximum
    testb $128, %r15b
    jnz .Lpair_words_reciprocal
    movq %r8, %rdx
    movq %r9, %rax
    divq %rbx
    movq %rax, %r10
    movq %rdx, %r11
    jmp .Lpair_words_bound
.Lpair_words_maximum:
    movq $-1, %r10
    movq %r9, %r11
    addq %rbx, %r11
    jc .Lpair_words_product
.Lpair_words_bound:
    movq %r10, %rax
    mulq %rbp
    cmpq %r11, %rdx
    jb .Lpair_words_reduce
    ja .Lpair_words_decrease
    cmpq %rsi, %rax
    jbe .Lpair_words_reduce
.Lpair_words_decrease:
    decq %r10
    addq %rbx, %r11
    jnc .Lpair_words_bound
.Lpair_words_product:
    movq %r10, %rax
    mulq %rbp
.Lpair_words_reduce:
    subq %rax, %rsi
    sbbq %rdx, %r11
    movq %rsi, %r9
    movq %r11, %r8
    jmp .Lpair_words_publish
.Lpair_words_reciprocal:
    movq %r8, %r11
    movq %r8, %rax
    mulq %rdi
    addq %r9, %rax
    adcq $0, %rdx
    leaq (%rdx,%r11), %r10
    movq %r10, %rax
    mulq %rbp
    subq %rax, %rsi
    sbbq %rdx, %r9
    sbbq $0, %r11
    movq %r10, %rax
    mulq %rbx
    subq %rax, %r9
    sbbq %rdx, %r11
.Lpair_words_reciprocal_bound:
    testq %r11, %r11
    jnz .Lpair_words_reciprocal_increase
    cmpq %rbx, %r9
    jb .Lpair_words_small_ready
    ja .Lpair_words_reciprocal_increase
    cmpq %rbp, %rsi
    jb .Lpair_words_small_ready
.Lpair_words_reciprocal_increase:
    subq %rbp, %rsi
    sbbq %rbx, %r9
    sbbq $0, %r11
    incq %r10
    jmp .Lpair_words_reciprocal_bound
.Lpair_words_near_radix:
    movq %r8, %r10
    movq %r8, %rax
    mulq %rdi
    addq %rax, %rsi
    adcq %rdx, %r9
    jc .Lpair_words_near_subtract
    cmpq %rbx, %r9
    jb .Lpair_words_small_ready
    cmpq %rbp, %rsi
    jb .Lpair_words_small_ready
.Lpair_words_near_subtract:
    subq %rbp, %rsi
    sbbq %rbx, %r9
    incq %r10
    jmp .Lpair_words_small_ready
.Lpair_words_small:
    xorl %r10d, %r10d
    cmpq %rbx, %r9
    jb .Lpair_words_small_ready
    ja .Lpair_words_small_subtract
    cmpq %rbp, %rsi
    jb .Lpair_words_small_ready
.Lpair_words_small_subtract:
    subq %rbp, %rsi
    sbbq %rbx, %r9
    movl $1, %r10d
.Lpair_words_small_ready:
    movq %r9, %r8
    movq %rsi, %r9
.Lpair_words_publish:
    movq %r10, (%r12,%r14,8)
    subq $1, %r14
    jnc .Lpair_words_digit
    jmp .Lpair_words_finish
    /* B^2 is congruent to one modulo B^2-1. Fold each incoming high
     * digit directly, retaining the carry beyond the double word. */
.Lpair_words_radix_minus_one:
    movq %r8, %r10
    movq (%r13,%r14,8), %rsi
    addq %r8, %rsi
    adcq $0, %r9
    jc .Lpair_words_fold_carry
    cmpq $-1, %r9
    jne .Lpair_words_fold_ready
    cmpq $-1, %rsi
    jne .Lpair_words_fold_ready
    xorl %esi, %esi
    xorl %r9d, %r9d
    incq %r10
    jmp .Lpair_words_fold_ready
.Lpair_words_fold_carry:
    addq $1, %rsi
    adcq $0, %r9
    incq %r10
.Lpair_words_fold_ready:
    movq %r9, %r8
    movq %rsi, %r9
    movq %r10, (%r12,%r14,8)
    subq $1, %r14
    jnc .Lpair_words_radix_minus_one
.Lpair_words_finish:
    movl %r15d, %ecx
    shrdq %cl, %r8, %r9
    shrq %cl, %r8
    movq (%rsp), %rsi
    movq %r9, (%rsi)
    movq %r8, 8(%rsi)
    movq 8(%rsp), %rax
    cmpq $1, -8(%r12,%rax,8)
    sbbq $0, %rax
    addq $32, %rsp
    .cfi_adjust_cfa_offset -32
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
    .cfi_endproc
.size numz_divide_pair_words, .-numz_divide_pair_words

/* The separate short entry omits low triangular products without changing exact division's hot loop.
 * R12 is the current quotient digit, R13 the high scratch word, and R14/R15 the active divisor prefix.
 * The two leading divisor words stay in RBP/RBX. One reciprocal supplies lower digit estimates;
 * the complete three-word residual remains live while lower products are subtracted. Shortening the
 * prefix can produce a multiple of B, carried into preceding quotient digits explicitly.
 * The controlled interface documents both sides of the error bound, not an exact remainder. */
.p2align 4
.hidden numz_divide_bounded_x86_64
.hidden numz_divide_bounded_recursive
.globl numz_divide_bounded_x86_64
.type numz_divide_bounded_x86_64, @function
numz_divide_bounded_x86_64:
    .cfi_startproc
    endbr64
    xorl %r9d, %r9d
    jmp .Lshort_divide_entry
.hidden numz_divide_bounded_bmi2
.globl numz_divide_bounded_bmi2
.type numz_divide_bounded_bmi2, @function
numz_divide_bounded_bmi2:
    endbr64
    movl $1, %r9d
.Lshort_divide_entry:
    cmpq $48, %r8
    jb .Lshort_divide_triangle
    movq %rdx, %rax
    subq %r8, %rax
    cmpq $24, %rax
    jae numz_divide_bounded_recursive
.Lshort_divide_triangle:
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
    subq $56, %rsp
    .cfi_adjust_cfa_offset 56
    movq %rdi, (%rsp)
    movq %r9, 48(%rsp)
    movq %r8, 24(%rsp)
    leaq -8(%rcx,%r8,8), %r14
    movq %r14, 16(%rsp)
    movq (%r14), %rbp
    movq -8(%r14), %rbx
    leaq (%rsi,%rdx,8), %r13
    subq %r8, %rdx
    movq %rdx, 32(%rsp)
    leaq (%rdi,%rdx,8), %r12
    leaq 1(%rdx), %rcx
    movq %rcx, 8(%rsp)
    /* Every descending digit is published before a later carry can read it. Only the extra high word is new. */
    movq $0, 8(%r12)
    movq %rbp, %rdx
    notq %rdx
    movq $-1, %rax
    divq %rbp
    movq %rax, %r8
.Lshort_divide_inverse:
    movq %r8, %rax
    mulq %rbx
    movq %rdx, %rcx
    movq %r8, %rax
    mulq %rbp
    addq %rbx, %rax
    adcq $0, %rdx
    addq %rcx, %rax
    adcq $0, %rdx
    addq %rbp, %rdx
    jnc .Lshort_divide_inverse_ready
    decq %r8
    jmp .Lshort_divide_inverse
.Lshort_divide_inverse_ready:
    movq %r8, 40(%rsp)
.Lshort_divide_step:
    movq 32(%rsp), %r15
    incq %r15
    cmpq 24(%rsp), %r15
    cmovaq 24(%rsp), %r15
    movl $2, %eax
    cmpq %rax, %r15
    cmovbq %rax, %r15
    movq %r15, %rax
    negq %rax
    movq 16(%rsp), %r14
    leaq 8(%r14,%rax,8), %r14
    leaq (%r13,%rax,8), %r11
.Lshort_divide_ensure_digit:
    cmpq %rbp, (%r13)
    jb .Lshort_divide_estimate
    movq %r15, %rdi
.Lshort_divide_compare:
    decq %rdi
    movq 8(%r11,%rdi,8), %rax
    cmpq (%r14,%rdi,8), %rax
    ja .Lshort_divide_radix
    jb .Lshort_divide_estimate
    testq %rdi, %rdi
    jnz .Lshort_divide_compare
.Lshort_divide_radix:
    movq %r14, %r8
    leaq 8(%r11), %r9
    movq %r15, %rdi
    clc
.Lshort_divide_radix_subtract:
    movq (%r8), %rax
    sbbq %rax, (%r9)
    leaq 8(%r8), %r8
    leaq 8(%r9), %r9
    decq %rdi
    jnz .Lshort_divide_radix_subtract
    leaq 8(%r12), %rdi
.Lshort_divide_radix_carry:
    addq $1, (%rdi)
    leaq 8(%rdi), %rdi
    jc .Lshort_divide_radix_carry
    jmp .Lshort_divide_ensure_digit
.Lshort_divide_estimate:
    movq (%r13), %rdx
    movq -8(%r13), %rax
    testq %rdx, %rdx
    jnz .Lshort_divide_nonzero
    cmpq %rbp, %rax
    jae .Lshort_divide_nonzero
    xorl %ecx, %ecx
    jmp .Lshort_divide_store
.Lshort_divide_nonzero:
    cmpq $0, 32(%rsp)
    je .Lshort_divide_guard_estimate
    cmpq %rbp, %rdx
    je .Lshort_divide_maximum
    movq %rdx, %r9
    movq %rax, %rsi
    movq %rdx, %rax
    mulq 40(%rsp)
    addq %rsi, %rax
    adcq $0, %rdx
    leaq (%rdx,%r9), %rcx
    addq $1, %rcx
    jnc .Lshort_divide_central_estimate
    decq %rcx
.Lshort_divide_central_estimate:
    movq %rcx, %rax
    mulq %rbx
    movq -16(%r13), %rdi
    subq %rax, %rdi
    sbbq %rdx, %rsi
    sbbq $0, %r9
    movq %rcx, %rax
    mulq %rbp
    subq %rax, %rsi
    sbbq %rdx, %r9
    testq %r9, %r9
    jns .Lshort_divide_reciprocal_bound
    decq %rcx
    addq %rbx, %rdi
    adcq %rbp, %rsi
    adcq $0, %r9
.Lshort_divide_reciprocal_bound:
    testq %r9, %r9
    jnz .Lshort_divide_reciprocal_increase
    cmpq %rbp, %rsi
    jb .Lshort_divide_reciprocal_ready
    ja .Lshort_divide_reciprocal_increase
    cmpq %rbx, %rdi
    jb .Lshort_divide_reciprocal_ready
.Lshort_divide_reciprocal_increase:
    subq %rbx, %rdi
    sbbq %rbp, %rsi
    sbbq $0, %r9
    incq %rcx
    jmp .Lshort_divide_reciprocal_bound
.Lshort_divide_reciprocal_ready:
    movq %rdi, -16(%r13)
    movq %rsi, -8(%r13)
    jmp .Lshort_divide_lower_product
.Lshort_divide_maximum:
    movq $-1, %rcx
    cmpq %rbx, %rax
    je .Lshort_divide_full_subtract
    movq %rax, %rsi
    addq %rbp, %rsi
    jc .Lshort_divide_partial_calculate
.Lshort_divide_correct:
    movq %rcx, %rax
    mulq %rbx
    cmpq %rsi, %rdx
    ja .Lshort_divide_reduce
    jb .Lshort_divide_partial_ready
    cmpq -16(%r13), %rax
    jbe .Lshort_divide_partial_ready
.Lshort_divide_reduce:
    decq %rcx
    addq %rbp, %rsi
    jnc .Lshort_divide_correct
.Lshort_divide_partial_calculate:
    movq %rcx, %rax
    mulq %rbx
.Lshort_divide_partial_ready:
    movq -16(%r13), %rdi
    subq %rax, %rdi
    sbbq %rdx, %rsi
    movq %rdi, -16(%r13)
    movq %rsi, -8(%r13)
.Lshort_divide_lower_product:
    subq $2, %r15
    jz .Lshort_divide_store
.Lshort_divide_subtract:
    cmpq $0, 48(%rsp)
    jne .Lshort_divide_bmi2_subtract
    movq %rcx, %r10
    movq %rcx, %rax
    mulq (%r14)
    movq %rax, %r8
    movq %rdx, %rsi
    xorl %edi, %edi
    leaq -1(%r15), %r9
    shrq $2, %r9
    jz .Lshort_divide_product_tail_setup
.Lshort_divide_product_four:
    movq %r10, %rax
    mulq 8(%r14,%rdi,8)
    subq %r8, (%r11,%rdi,8)
    adcq %rsi, %rax
    adcq $0, %rdx
    movq %rax, %r8
    movq %rdx, %rsi
    movq %r10, %rax
    mulq 16(%r14,%rdi,8)
    subq %r8, 8(%r11,%rdi,8)
    adcq %rsi, %rax
    adcq $0, %rdx
    movq %rax, %r8
    movq %rdx, %rsi
    movq %r10, %rax
    mulq 24(%r14,%rdi,8)
    subq %r8, 16(%r11,%rdi,8)
    adcq %rsi, %rax
    adcq $0, %rdx
    movq %rax, %r8
    movq %rdx, %rsi
    movq %r10, %rax
    mulq 32(%r14,%rdi,8)
    subq %r8, 24(%r11,%rdi,8)
    adcq %rsi, %rax
    adcq $0, %rdx
    movq %rax, %r8
    movq %rdx, %rsi
    addq $4, %rdi
    decq %r9
    jnz .Lshort_divide_product_four
.Lshort_divide_product_tail_setup:
    movq %r15, %r9
    subq %rdi, %r9
    decq %r9
    jz .Lshort_divide_product_last
.Lshort_divide_product:
    movq %r10, %rax
    mulq 8(%r14,%rdi,8)
    subq %r8, (%r11,%rdi,8)
    adcq %rsi, %rax
    adcq $0, %rdx
    movq %rax, %r8
    movq %rdx, %rsi
    incq %rdi
    decq %r9
    jnz .Lshort_divide_product
    jmp .Lshort_divide_product_last
.Lshort_divide_bmi2_subtract:
    movq %rcx, %rdx
    mulxq (%r14), %r8, %rsi
    xorl %edi, %edi
    leaq -1(%r15), %r9
    shrq $2, %r9
    jz .Lshort_divide_bmi2_tail_setup
.Lshort_divide_bmi2_four:
    mulxq 8(%r14,%rdi,8), %rax, %r10
    subq %r8, (%r11,%rdi,8)
    adcq %rsi, %rax
    adcq $0, %r10
    mulxq 16(%r14,%rdi,8), %r8, %rsi
    subq %rax, 8(%r11,%rdi,8)
    adcq %r10, %r8
    adcq $0, %rsi
    mulxq 24(%r14,%rdi,8), %rax, %r10
    subq %r8, 16(%r11,%rdi,8)
    adcq %rsi, %rax
    adcq $0, %r10
    mulxq 32(%r14,%rdi,8), %r8, %rsi
    subq %rax, 24(%r11,%rdi,8)
    adcq %r10, %r8
    adcq $0, %rsi
    addq $4, %rdi
    decq %r9
    jnz .Lshort_divide_bmi2_four
.Lshort_divide_bmi2_tail_setup:
    movq %r15, %r9
    subq %rdi, %r9
    decq %r9
    jz .Lshort_divide_bmi2_last
.Lshort_divide_bmi2_tail:
    mulxq 8(%r14,%rdi,8), %rax, %r10
    subq %r8, (%r11,%rdi,8)
    adcq %rsi, %rax
    adcq $0, %r10
    movq %rax, %r8
    movq %r10, %rsi
    incq %rdi
    decq %r9
    jnz .Lshort_divide_bmi2_tail
.Lshort_divide_bmi2_last:
    movq %rcx, %r10
.Lshort_divide_product_last:
    subq %r8, (%r11,%rdi,8)
    movq %rsi, %r8
    adcq $0, %r8
    movq %r10, %rcx
    addq $2, %r15
    subq %r8, -16(%r13)
    sbbq $0, -8(%r13)
    /* Exact prefix division left a zero high residual. This borrow alone proves full underflow. */
    jnc .Lshort_divide_store
.Lshort_divide_underflow:
    decq %rcx
    movq %r14, %r8
    movq %r11, %r9
    movq %r15, %rdi
    clc
.Lshort_divide_add_back:
    movq (%r8), %rax
    adcq %rax, (%r9)
    leaq 8(%r8), %r8
    leaq 8(%r9), %r9
    decq %rdi
    jnz .Lshort_divide_add_back
    jmp .Lshort_divide_store
.Lshort_divide_full_subtract:
    /* Equal two-word prefixes can leave a third residual word. Keep this rare
     * complete subtraction outside the common lower-product loop's instruction span. */
    xorl %r8d, %r8d
    xorl %edi, %edi
.Lshort_divide_full_word:
    movq %rcx, %rax
    mulq (%r14,%rdi,8)
    addq %r8, %rax
    adcq $0, %rdx
    subq %rax, (%r11,%rdi,8)
    adcq $0, %rdx
    movq %rdx, %r8
    incq %rdi
    cmpq %r15, %rdi
    jb .Lshort_divide_full_word
    subq %r8, (%r13)
    jnc .Lshort_divide_store
    jmp .Lshort_divide_underflow
.Lshort_divide_guard_estimate:
    /* For B=2^64 and the normalised two-word prefix D, M=B+m=floor((B^3-1)/D).
     * q0=h+high(h*m+middle) is a lower estimate of the exact prefix digit with deficit below four.
     * Adding four keeps an upper quotient while replacing correction/subtraction of a discarded digit.
     * The controlled caller includes these four extra units in its full rounding enclosure. */
    movq %rdx, %r9
    movq %rax, %rsi
    movq %rdx, %rax
    mulq 40(%rsp)
    addq %rsi, %rax
    adcq $0, %rdx
    leaq (%rdx,%r9), %rcx
    addq $4, %rcx
    jnc .Lshort_divide_store
    leaq 8(%r12), %rdi
.Lshort_divide_guard_carry:
    addq $1, (%rdi)
    leaq 8(%rdi), %rdi
    jc .Lshort_divide_guard_carry
.Lshort_divide_store:
    /* Either the low subtraction fit or its one-divisor add-back cancelled the high borrow. */
    movq $0, (%r13)
    movq %rcx, (%r12)
    leaq -8(%r12), %r12
    leaq -8(%r13), %r13
    subq $1, 32(%rsp)
    jnc .Lshort_divide_step
    movq (%rsp), %rdx
    movq 8(%rsp), %rax
    incq %rax
.Lshort_divide_length:
    cmpq $0, -8(%rdx,%rax,8)
    jne .Lshort_divide_done
    decq %rax
    jnz .Lshort_divide_length
.Lshort_divide_done:
    addq $56, %rsp
    .cfi_adjust_cfa_offset -56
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
    .cfi_endproc
.size numz_divide_bounded_x86_64, .-numz_divide_bounded_x86_64
.size numz_divide_bounded_bmi2, .-numz_divide_bounded_bmi2
.section .note.GNU-stack,"",@progbits
