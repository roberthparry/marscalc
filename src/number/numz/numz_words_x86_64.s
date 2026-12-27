/**
 * @file numz_words_x86_64.s
 * @brief Complete baseline x86-64 integer arithmetic and copy kernels.
 *
 * Independently written System V ELF routines implement the complete operations,
 * including zero counts, paired four-word groups and up to three remaining words. The carry flag stays
 * live from the first word through the remainder, without round-tripping through
 * a C variable. Exact input/output aliases are supported; partial overlaps are
 * not. Carry/borrow entries use only caller-saved registers. Multiplication
 * uses baseline MUL/ADC instructions, preserving registers only where each
 * product kernel requires them. A three-word remainder overlaps the first two
 * products before adding the incoming carry; exact eight-word blocks bypass
 * the empty remainder checks. An exactly two-word remainder publishes its carry
 * directly without advancing exhausted inputs. These paths preserve exact aliases.
 * The short-operand kernels combine arithmetic, propagation and common high-word
 * copies. Their unaligned vector copies use baseline SSE2; disjoint vector/scalar
 * tails stay within the supplied magnitude. Tails above 64 words delegate to
 * the C runtime's memcpy, saving registers only around that larger-copy call.
 * The copy entry uses complete vector packets and disjoint bounded tails, returning success so the
 * value owner can tail-call it without retaining a stack frame. General magnitude
 * entries process arbitrary common lengths, retain carries
 * in hardware, and share the short entries' high-tail code and normalisation.
 * Every entry reaches shared code with the same entry stack and volatile-register
 * convention; no number storage layout is exposed to assembly.
 * Exact interpolation division uses modular multiplication and quotient thresholds
 * with a bounded carry held in volatile registers; no full product-high is needed.
 * Word quotient/remainder division uses direct DIV on short spans and a normalised
 * reciprocal with exact unsigned corrections on longer spans. The scalar length
 * and remainder return in registers; the C owner publishes its result metadata.
 * Balanced ten- through fifteen-word products use fixed columns and a volatile
 * cached multiplier word. Ten- through nineteen-word squares fuse diagonal
 * products into emitted columns, retaining both carry words in volatile registers.
 * Their first products initialise accumulators directly; final columns omit dead clears.
 */
.text

.p2align 4
.globl numz_words_negate
.hidden numz_words_negate
.type numz_words_negate, @function
numz_words_negate:
    .cfi_startproc
    endbr64
    movl %ecx, %eax
    testq %rdx, %rdx
    jz .Lnegate_done
    testl %eax, %eax
    jnz .Lnegate_complement
.Lnegate_prefix:
    movq (%rsi), %r8
    negq %r8
    movq %r8, (%rdi)
    leaq 8(%rsi), %rsi
    leaq 8(%rdi), %rdi
    decq %rdx
    testq %r8, %r8
    jnz .Lnegate_nonzero
    testq %rdx, %rdx
    jnz .Lnegate_prefix
    ret
.Lnegate_nonzero:
    movl $1, %eax
.Lnegate_complement:
    pcmpeqd %xmm2, %xmm2
    cmpq $4, %rdx
    jb .Lnegate_pair
.Lnegate_four:
    movdqu (%rsi), %xmm0
    movdqu 16(%rsi), %xmm1
    pxor %xmm2, %xmm0
    pxor %xmm2, %xmm1
    movups %xmm0, (%rdi)
    movups %xmm1, 16(%rdi)
    leaq 32(%rsi), %rsi
    leaq 32(%rdi), %rdi
    subq $4, %rdx
    cmpq $4, %rdx
    jae .Lnegate_four
.Lnegate_pair:
    cmpq $2, %rdx
    jb .Lnegate_tail
    movdqu (%rsi), %xmm0
    pxor %xmm2, %xmm0
    movups %xmm0, (%rdi)
    leaq 16(%rsi), %rsi
    leaq 16(%rdi), %rdi
    subq $2, %rdx
.Lnegate_tail:
    testq %rdx, %rdx
    jz .Lnegate_done
    movq (%rsi), %r8
    notq %r8
    movq %r8, (%rdi)
.Lnegate_done:
    ret
    .cfi_endproc
.size numz_words_negate, .-numz_words_negate

/* SysV output RDI, input RSI, count RDX. ADC doubles the loaded register,
 * consuming the previous word's high bit without loading the input twice.
 * LEA and DEC retain CF across complete groups and the bounded sign-tested tail.
 * The magnitude entry keeps its original count and high-word destination in
 * volatile registers, avoiding a second owner-side frame and carry publication. */
.p2align 4
.globl numz_words_double_magnitude
.type numz_words_double_magnitude, @function
numz_words_double_magnitude:
    .cfi_startproc
    endbr64
    movq %rdx, %r9
    jmp .Ldouble_common
    .cfi_endproc
.size numz_words_double_magnitude, .-numz_words_double_magnitude

.p2align 4
.globl numz_words_double
.type numz_words_double, @function
numz_words_double:
    .cfi_startproc
    endbr64
    xorl %r9d, %r9d
.Ldouble_common:
    testq %rdx, %rdx
    jz .Ldouble_empty
    leaq (%rdi,%rdx,8), %r10
    movq %rdx, %r8
    shrq $2, %rdx
    andq $3, %r8
    testq %rdx, %rdx
    clc
    jz .Ldouble_tail
.p2align 4
.Ldouble_four:
    movq 0(%rsi), %rax
    adcq %rax, %rax
    movq %rax, 0(%rdi)
    movq 8(%rsi), %rax
    adcq %rax, %rax
    movq %rax, 8(%rdi)
    movq 16(%rsi), %rax
    adcq %rax, %rax
    movq %rax, 16(%rdi)
    movq 24(%rsi), %rax
    adcq %rax, %rax
    movq %rax, 24(%rdi)
    leaq 32(%rsi), %rsi
    leaq 32(%rdi), %rdi
    decq %rdx
    jnz .Ldouble_four
.Ldouble_tail:
    decl %r8d
    js .Ldouble_done
    movq 0(%rsi), %rax
    adcq %rax, %rax
    movq %rax, 0(%rdi)
    decl %r8d
    js .Ldouble_done
    movq 8(%rsi), %rax
    adcq %rax, %rax
    movq %rax, 8(%rdi)
    decl %r8d
    js .Ldouble_done
    movq 16(%rsi), %rax
    adcq %rax, %rax
    movq %rax, 16(%rdi)
.Ldouble_done:
    setc %al
    movzbl %al, %eax
    testq %r9, %r9
    jz .Ldouble_return
    testl %eax, %eax
    jz .Ldouble_length
    movq %rax, (%r10)
.Ldouble_length:
    addq %r9, %rax
.Ldouble_return:
    ret
.Ldouble_empty:
    xorl %eax, %eax
    ret
    .cfi_endproc
.size numz_words_double, .-numz_words_double

/* Copy complete packets followed by the minimum vector/scalar tail, acknowledging success for a
 * tail call from the owning value API. SysV: RDI output, RSI input, RDX count.
 * Exact aliases are valid. Larger transfers retain the runtime memcpy policy. */
.p2align 4
.globl numz_words_copy
.type numz_words_copy, @function
numz_words_copy:
    .cfi_startproc
    endbr64
    cmpq $64, %rdx
    ja .Lcopy_large
    cmpq $8, %rdx
    jb .Lcopy_tail
    cmpq $16, %rdx
    jb .Lcopy_eight
    testb $8, %dil
    jnz .Lcopy_align_word
.p2align 4
.Lcopy_sixteen:
    movdqu 0(%rsi), %xmm0
    movdqu 16(%rsi), %xmm1
    movdqu 32(%rsi), %xmm2
    movdqu 48(%rsi), %xmm3
    movdqu 64(%rsi), %xmm4
    movdqu 80(%rsi), %xmm5
    movdqu 96(%rsi), %xmm6
    movdqu 112(%rsi), %xmm7
    movups %xmm0, 0(%rdi)
    movups %xmm1, 16(%rdi)
    movups %xmm2, 32(%rdi)
    movups %xmm3, 48(%rdi)
    movups %xmm4, 64(%rdi)
    movups %xmm5, 80(%rdi)
    movups %xmm6, 96(%rdi)
    movups %xmm7, 112(%rdi)
    subq $16, %rdx
    jz .Lcopy_done
    leaq 128(%rsi), %rsi
    leaq 128(%rdi), %rdi
    cmpq $16, %rdx
    jae .Lcopy_sixteen
.Lcopy_eight_or_tail:
    cmpq $8, %rdx
    jb .Lcopy_tail
.Lcopy_eight:
    movdqu 0(%rsi), %xmm0
    movdqu 16(%rsi), %xmm1
    movdqu 32(%rsi), %xmm2
    movdqu 48(%rsi), %xmm3
    movups %xmm0, 0(%rdi)
    movups %xmm1, 16(%rdi)
    movups %xmm2, 32(%rdi)
    movups %xmm3, 48(%rdi)
    subq $8, %rdx
    jz .Lcopy_done
    leaq 64(%rsi), %rsi
    leaq 64(%rdi), %rdi
.Lcopy_tail:
    cmpq $4, %rdx
    jb .Lcopy_below_four
    movdqu 0(%rsi), %xmm0
    movdqu 16(%rsi), %xmm1
    movups %xmm0, 0(%rdi)
    movups %xmm1, 16(%rdi)
    je .Lcopy_done
    cmpq $6, %rdx
    jb .Lcopy_five
    movdqu 32(%rsi), %xmm0
    movups %xmm0, 32(%rdi)
    je .Lcopy_done
.Lcopy_seven:
    movq 48(%rsi), %rax
    movq %rax, 48(%rdi)
    movl $1, %eax
    ret
.Lcopy_five:
    movq 32(%rsi), %rax
    movq %rax, 32(%rdi)
    movl $1, %eax
    ret
.Lcopy_below_four:
    cmpq $2, %rdx
    jb .Lcopy_below_two
    movdqu (%rsi), %xmm0
    movups %xmm0, (%rdi)
    je .Lcopy_done
    movq 16(%rsi), %rax
    movq %rax, 16(%rdi)
    movl $1, %eax
    ret
.Lcopy_below_two:
    testq %rdx, %rdx
    jz .Lcopy_done
    movq (%rsi), %rax
    movq %rax, (%rdi)
.Lcopy_done:
    movl $1, %eax
    ret
.Lcopy_align_word:
    movq (%rsi), %rax
    movq %rax, (%rdi)
    leaq 8(%rsi), %rsi
    leaq 8(%rdi), %rdi
    decq %rdx
    cmpq $16, %rdx
    jb .Lcopy_eight_or_tail
    jmp .Lcopy_sixteen
.Lcopy_large:
    cmpq %rsi, %rdi
    je .Lcopy_done
    shlq $3, %rdx
    subq $8, %rsp
    .cfi_adjust_cfa_offset 8
    call memcpy@PLT
    addq $8, %rsp
    .cfi_adjust_cfa_offset -8
    movl $1, %eax
    ret
    .cfi_endproc
.size numz_words_copy, .-numz_words_copy

/* SysV: output RDI, left RSI, left count RDX, right RCX, right count R8.
 * Wider outer spans select the separate paired-row kernel after fixed narrow
 * shapes. The remaining single-row kernel uses the register contract below.
 * R9 retains the left length, RDI its four-word limit, R10 the current index,
 * R11 the current output row, R12 its multiplier, and RBX the carry/high result.
 * Source and output bases never need per-word updates; the owner already knows
 * the maximum product length. Only RBX and R12 need preserving here.
 * Both magnitudes are normalised. Exact output/input aliases are valid for a
 * right magnitude of at most three words or two four-word inputs; other products
 * require disjoint output. */
.p2align 4
.globl numz_words_mul
.type numz_words_mul, @function
numz_words_mul:
    .cfi_startproc
    endbr64
    testq %rdx, %rdx
    jz .Lmul_empty
    testq %r8, %r8
    jz .Lmul_empty
    cmpq $1, %r8
    je .Lmul_one_word
    cmpq $2, %r8
    je .Lmul_two_normalised
    cmpq $3, %r8
    je .Lmul_three_normalised
    cmpq $4, %rdx
    je .Lmul_four_normalised
    cmpq $8, %rdx
    jne .Lmul_not_eight
    cmpq $4, %r8
    je .Lmul_fixed_eight_four
    cmpq $8, %r8
    je .Lmul_fixed_eight_eight
    jmp .Lmul_general_rows
.Lmul_not_eight:
    cmpq $5, %rdx
    jne .Lmul_not_five
    cmpq $5, %r8
    je .Lmul_fixed_five_five
    jmp .Lmul_general_rows
.Lmul_not_five:
    cmpq $9, %rdx
    jb .Lmul_general_rows
    jne .Lmul_medium_fixed
    cmpq $9, %r8
    je .Lmul_fixed_nine_nine
    jmp .Lmul_general_rows
.Lmul_medium_fixed:
    leaq -10(%rdx), %rax
    cmpq $5, %rax
    ja .Lmul_general_rows
    cmpq %rdx, %r8
    jne .Lmul_general_rows
    leaq .Lmul_medium_table(%rip), %r11
    movslq (%r11,%rax,4), %rax
    addq %r11, %rax
    jmp *%rax
.Lmul_general_rows:
    cmpq $7, %r8
    jae numz_words_mul_basecase
    pushq %rbx
    .cfi_adjust_cfa_offset 8
    .cfi_offset %rbx, -16
    pushq %r12
    .cfi_adjust_cfa_offset 8
    .cfi_offset %r12, -24
    movq %rdx, %r9
    movq %rdi, %r11
    movq %rdx, %rdi
    andq $-4, %rdi
    movq (%rcx), %r12
    xorl %ebx, %ebx
    xorl %r10d, %r10d
.p2align 4
.Lmul_first_four:
    movq 0(%rsi,%r10,8), %rax
    mulq %r12
    addq %rbx, %rax
    adcq $0, %rdx
    movq %rax, 0(%r11,%r10,8)
    movq %rdx, %rbx
    movq 8(%rsi,%r10,8), %rax
    mulq %r12
    addq %rbx, %rax
    adcq $0, %rdx
    movq %rax, 8(%r11,%r10,8)
    movq %rdx, %rbx
    movq 16(%rsi,%r10,8), %rax
    mulq %r12
    addq %rbx, %rax
    adcq $0, %rdx
    movq %rax, 16(%r11,%r10,8)
    movq %rdx, %rbx
    movq 24(%rsi,%r10,8), %rax
    mulq %r12
    addq %rbx, %rax
    adcq $0, %rdx
    movq %rax, 24(%r11,%r10,8)
    movq %rdx, %rbx
    addq $4, %r10
    cmpq %rdi, %r10
    jb .Lmul_first_four
.Lmul_first_tail:
    testb $2, %r9b
    jz .Lmul_first_tail_one
    movq 0(%rsi,%r10,8), %rax
    mulq %r12
    addq %rbx, %rax
    adcq $0, %rdx
    movq %rax, 0(%r11,%r10,8)
    movq %rdx, %rbx
    movq 8(%rsi,%r10,8), %rax
    mulq %r12
    addq %rbx, %rax
    adcq $0, %rdx
    movq %rax, 8(%r11,%r10,8)
    movq %rdx, %rbx
.Lmul_first_tail_one:
    testb $1, %r9b
    jz .Lmul_first_done
    movq -8(%rsi,%r9,8), %rax
    mulq %r12
    addq %rbx, %rax
    adcq $0, %rdx
    movq %rax, -8(%r11,%r9,8)
    movq %rdx, %rbx
.Lmul_first_done:
    movq %rbx, (%r11,%r9,8)
    decq %r8
    jz .Lmul_done
    addq $8, %rcx
    addq $8, %r11
.Lmul_next_row:
    movq (%rcx), %r12
    xorl %ebx, %ebx
    xorl %r10d, %r10d
.p2align 4
.Lmul_accumulate_four:
    movq 0(%rsi,%r10,8), %rax
    mulq %r12
    addq 0(%r11,%r10,8), %rax
    adcq $0, %rdx
    addq %rbx, %rax
    adcq $0, %rdx
    movq %rax, 0(%r11,%r10,8)
    movq %rdx, %rbx
    movq 8(%rsi,%r10,8), %rax
    mulq %r12
    addq 8(%r11,%r10,8), %rax
    adcq $0, %rdx
    addq %rbx, %rax
    adcq $0, %rdx
    movq %rax, 8(%r11,%r10,8)
    movq %rdx, %rbx
    movq 16(%rsi,%r10,8), %rax
    mulq %r12
    addq 16(%r11,%r10,8), %rax
    adcq $0, %rdx
    addq %rbx, %rax
    adcq $0, %rdx
    movq %rax, 16(%r11,%r10,8)
    movq %rdx, %rbx
    movq 24(%rsi,%r10,8), %rax
    mulq %r12
    addq 24(%r11,%r10,8), %rax
    adcq $0, %rdx
    addq %rbx, %rax
    adcq $0, %rdx
    movq %rax, 24(%r11,%r10,8)
    movq %rdx, %rbx
    addq $4, %r10
    cmpq %rdi, %r10
    jb .Lmul_accumulate_four
.Lmul_accumulate_tail:
    testb $2, %r9b
    jz .Lmul_accumulate_tail_one
    movq 0(%rsi,%r10,8), %rax
    mulq %r12
    addq 0(%r11,%r10,8), %rax
    adcq $0, %rdx
    addq %rbx, %rax
    adcq $0, %rdx
    movq %rax, 0(%r11,%r10,8)
    movq %rdx, %rbx
    movq 8(%rsi,%r10,8), %rax
    mulq %r12
    addq 8(%r11,%r10,8), %rax
    adcq $0, %rdx
    addq %rbx, %rax
    adcq $0, %rdx
    movq %rax, 8(%r11,%r10,8)
    movq %rdx, %rbx
.Lmul_accumulate_tail_one:
    testb $1, %r9b
    jz .Lmul_row_done
    movq -8(%rsi,%r9,8), %rax
    mulq %r12
    addq -8(%r11,%r9,8), %rax
    adcq $0, %rdx
    addq %rbx, %rax
    adcq $0, %rdx
    movq %rax, -8(%r11,%r9,8)
    movq %rdx, %rbx
.Lmul_row_done:
    movq %rbx, (%r11,%r9,8)
    addq $8, %rcx
    addq $8, %r11
    decq %r8
    jnz .Lmul_next_row
.Lmul_done:
    movq %rbx, %rax
    popq %r12
    .cfi_restore %r12
    .cfi_adjust_cfa_offset -8
    popq %rbx
    .cfi_restore %rbx
    .cfi_adjust_cfa_offset -8
    ret
.Lmul_empty:
    xorl %eax, %eax
    ret
/* Narrow products return the same high word directly from their specialised entries. */
.Lmul_one_word:
    movq (%rcx), %rcx
    jmp numz_words_mul_word
.Lmul_two_normalised:
    pushq %rbx
    .cfi_adjust_cfa_offset 8
    .cfi_offset %rbx, -16
    subq $16, %rsp
    .cfi_adjust_cfa_offset 16
    leaq 8(%rdi,%rdx,8), %rbx
    movq %rsp, %r8
    call numz_words_mul_two
    movq (%rbx), %rax
    addq $16, %rsp
    .cfi_adjust_cfa_offset -16
    popq %rbx
    .cfi_restore %rbx
    .cfi_adjust_cfa_offset -8
    ret
.Lmul_three_normalised:
    jmp numz_words_mul_three
.Lmul_four_normalised:
    movq %rcx, %rdx
    jmp numz_words_mul_four
    .cfi_endproc
.size numz_words_mul, .-numz_words_mul

/* Fixed products through twelve words use one or two three-column rolling windows.
 * Add A[i]*B[0] at its near column and A[i]*B[1] one column higher, then
 * publish the completed near word. Rotating register roles eliminates the
 * explicit 65-bit carry and preceding-product copies. The highest addition
 * cannot overflow: a completed prefix of i+1 source words times a two-word
 * magnitude is strictly below 2^(64*(i+3)). Reload A[i] before publishing it
 * so every exact alias remains valid. No competitor instructions are copied.
 * SysV: output RDI, input RSI, count RDX, right RCX, length destination R8.
 * Cache both multiplier words before selecting the count-specific path. Its
 * independent comparisons can overlap their load latency; every later path
 * captures the length destination before moving the low multiplier into R8.
 * Seed the fixed windows directly from the first two products: no additions to
 * known zeroes or accumulator clearing are needed for their first column.
 * Longer spans split into two independent rolling
 * windows and join their two-word overlap. Every path preserves exact aliases
 * and publishes the normalised length without knowing the value owner's layout.
 * Only the final two output words may temporarily hold the count/destination;
 * these lie beyond either input span and are replaced by the final product. */
.p2align 4
.globl numz_words_mul_two
.type numz_words_mul_two, @function
numz_words_mul_two:
    .cfi_startproc
    endbr64
    testq %rdx, %rdx
    jz .Lmul_two_empty
    movq (%rcx), %rax
    movq 8(%rcx), %r9
    cmpq $4, %rdx
    je .Lmul_two_fixed_4
    cmpq $5, %rdx
    je .Lmul_two_fixed_5
    cmpq $8, %rdx
    ja .Lmul_two_more
    cmpq $3, %rdx
    jbe .Lmul_two_lower_fixed
    cmpq $7, %rdx
    jb .Lmul_two_fixed_6
    je .Lmul_two_fixed_7
    jmp .Lmul_two_fixed_8
.Lmul_two_lower_fixed:
    cmpq $2, %rdx
    jne .Lmul_two_fixed_3
    jmp .Lmul_two_fixed_2
.Lmul_two_more:
    cmpq $11, %rdx
    ja .Lmul_two_larger
    cmpq $10, %rdx
    jb .Lmul_two_fixed_9
    je .Lmul_two_fixed_10
    jmp .Lmul_two_fixed_11
.Lmul_two_larger:
    cmpq $12, %rdx
    je .Lmul_two_fixed_12
    cmpq $17, %rdx
    ja .Lmul_two_parallel
    leaq .Lmul_two_medium_table(%rip), %r11
    movslq -52(%r11,%rdx,4), %r10
    addq %r11, %r10
    jmp *%r10
/* For longer spans, multiply the lower and upper halves concurrently. Each
 * half has an independent rolling window, so neither carry chain serialises the
 * other. Their output columns are disjoint; retain the lower half's final two
 * words until the upper half is complete, then add the two-word overlap. Exact
 * input aliases remain safe because every column reads its source before storing.
 * There is no extra buffer: the final two unwritten words retain count/destination.
 * Six saved registers amortise over spans of at least eighteen words. */
.Lmul_two_parallel:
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
    leaq (%rdi,%rdx,8), %rbp
    movq %rdx, (%rbp)
    movq %r8, 8(%rbp)
    movq %rdx, %rbx
    shrq $1, %rbx
    leaq (,%rbx,8), %r15
    movq %rax, %r8
    xorl %ecx, %ecx
    xorl %r10d, %r10d
    xorl %r12d, %r12d
    xorl %r13d, %r13d
.p2align 4
.Lmul_two_parallel_loop:
    xorl %r11d, %r11d
    movq 0(%rsi), %rax
    mulq %r8
    addq %rax, %rcx
    adcq %rdx, %r10
    adcq $0, %r11
    xorl %r14d, %r14d
    movq 0(%rsi,%r15), %rax
    mulq %r8
    addq %rax, %r12
    adcq %rdx, %r13
    adcq $0, %r14
    movq 0(%rsi), %rax
    mulq %r9
    addq %rax, %r10
    adcq %rdx, %r11
    movq %rcx, 0(%rdi)
    movq 0(%rsi,%r15), %rax
    mulq %r9
    addq %rax, %r13
    adcq %rdx, %r14
    movq %r12, 0(%rdi,%r15)
    xorl %ecx, %ecx
    movq 8(%rsi), %rax
    mulq %r8
    addq %rax, %r10
    adcq %rdx, %r11
    adcq $0, %rcx
    xorl %r12d, %r12d
    movq 8(%rsi,%r15), %rax
    mulq %r8
    addq %rax, %r13
    adcq %rdx, %r14
    adcq $0, %r12
    movq 8(%rsi), %rax
    mulq %r9
    addq %rax, %r11
    adcq %rdx, %rcx
    movq %r10, 8(%rdi)
    movq 8(%rsi,%r15), %rax
    mulq %r9
    addq %rax, %r14
    adcq %rdx, %r12
    movq %r13, 8(%rdi,%r15)
    xorl %r10d, %r10d
    movq 16(%rsi), %rax
    mulq %r8
    addq %rax, %r11
    adcq %rdx, %rcx
    adcq $0, %r10
    xorl %r13d, %r13d
    movq 16(%rsi,%r15), %rax
    mulq %r8
    addq %rax, %r14
    adcq %rdx, %r12
    adcq $0, %r13
    movq 16(%rsi), %rax
    mulq %r9
    addq %rax, %rcx
    adcq %rdx, %r10
    movq %r11, 16(%rdi)
    movq 16(%rsi,%r15), %rax
    mulq %r9
    addq %rax, %r12
    adcq %rdx, %r13
    movq %r14, 16(%rdi,%r15)
    addq $24, %rsi
    addq $24, %rdi
    subq $3, %rbx
    cmpq $3, %rbx
    jae .Lmul_two_parallel_loop
    testq %rbx, %rbx
    jz .Lmul_two_parallel_suffix
    cmpq $2, %rbx
    je .Lmul_two_parallel_tail_two
    xorl %r11d, %r11d
    movq 0(%rsi), %rax
    mulq %r8
    addq %rax, %rcx
    adcq %rdx, %r10
    adcq $0, %r11
    xorl %r14d, %r14d
    movq 0(%rsi,%r15), %rax
    mulq %r8
    addq %rax, %r12
    adcq %rdx, %r13
    adcq $0, %r14
    movq 0(%rsi), %rax
    mulq %r9
    addq %rax, %r10
    adcq %rdx, %r11
    movq %rcx, 0(%rdi)
    movq 0(%rsi,%r15), %rax
    mulq %r9
    addq %rax, %r13
    adcq %rdx, %r14
    movq %r12, 0(%rdi,%r15)
    addq $8, %rsi
    addq $8, %rdi
    movq %r10, %rcx
    movq %r11, %r10
    movq %r13, %r12
    movq %r14, %r13
    jmp .Lmul_two_parallel_suffix
.Lmul_two_parallel_tail_two:
    xorl %r11d, %r11d
    movq 0(%rsi), %rax
    mulq %r8
    addq %rax, %rcx
    adcq %rdx, %r10
    adcq $0, %r11
    xorl %r14d, %r14d
    movq 0(%rsi,%r15), %rax
    mulq %r8
    addq %rax, %r12
    adcq %rdx, %r13
    adcq $0, %r14
    movq 0(%rsi), %rax
    mulq %r9
    addq %rax, %r10
    adcq %rdx, %r11
    movq %rcx, 0(%rdi)
    movq 0(%rsi,%r15), %rax
    mulq %r9
    addq %rax, %r13
    adcq %rdx, %r14
    movq %r12, 0(%rdi,%r15)
    xorl %ecx, %ecx
    movq 8(%rsi), %rax
    mulq %r8
    addq %rax, %r10
    adcq %rdx, %r11
    adcq $0, %rcx
    xorl %r12d, %r12d
    movq 8(%rsi,%r15), %rax
    mulq %r8
    addq %rax, %r13
    adcq %rdx, %r14
    adcq $0, %r12
    movq 8(%rsi), %rax
    mulq %r9
    addq %rax, %r11
    adcq %rdx, %rcx
    movq %r10, 8(%rdi)
    movq 8(%rsi,%r15), %rax
    mulq %r9
    addq %rax, %r14
    adcq %rdx, %r12
    movq %r13, 8(%rdi,%r15)
    addq $16, %rsi
    addq $16, %rdi
    movq %rcx, %r10
    movq %r11, %rcx
    movq %r12, %r13
    movq %r14, %r12
.Lmul_two_parallel_suffix:
    testb $1, (%rbp)
    jz .Lmul_two_parallel_publish
    xorl %r14d, %r14d
    movq (%rsi,%r15), %rax
    mulq %r8
    addq %rax, %r12
    adcq %rdx, %r13
    adcq $0, %r14
    movq (%rsi,%r15), %rax
    mulq %r9
    addq %rax, %r13
    adcq %rdx, %r14
    movq %r12, (%rdi,%r15)
    movq %r13, %r12
    movq %r14, %r13
.Lmul_two_parallel_publish:
    movq (%rbp), %rbx
    movq 8(%rbp), %r8
    movq %r12, (%rbp)
    movq %r13, 8(%rbp)
    addq %rcx, (%rdi)
    adcq %r10, 8(%rdi)
    jnc .Lmul_two_parallel_done
    leaq 16(%rdi), %rax
    leaq 16(%rbp), %rsi
.Lmul_two_parallel_carry:
    addq $1, (%rax)
    jnc .Lmul_two_parallel_done
    addq $8, %rax
    cmpq %rsi, %rax
    jb .Lmul_two_parallel_carry
.Lmul_two_parallel_done:
    cmpq $1, 8(%rbp)
    leaq 2(%rbx), %rbx
    sbbq $0, %rbx
    movq %rbx, (%r8)
    movl $1, %eax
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
/* Empty inputs leave even a supplied length destination untouched. */
.Lmul_two_empty:
    movl $1, %eax
    ret
/* Fixed 2-by-two window, with no stack frame or callee-saved registers. */
.p2align 4
.Lmul_two_fixed_2:
    movq %r8, 24(%rdi)
    movq %rax, %r8
    movq 0(%rsi), %rax
    mulq %r8
    movq %rax, %rcx
    movq %rdx, %r10
    movq 0(%rsi), %rax
    mulq %r9
    addq %rax, %r10
    adcq $0, %rdx
    movq %rdx, %r11
    movq %rcx, 0(%rdi)
    xorl %ecx, %ecx
    movq 8(%rsi), %rax
    mulq %r8
    addq %rax, %r10
    adcq %rdx, %r11
    adcq $0, %rcx
    movq 24(%rdi), %r8
    movq 8(%rsi), %rax
    mulq %r9
    addq %rax, %r11
    adcq %rdx, %rcx
    movq %r10, 8(%rdi)
    movq %r11, 16(%rdi)
    movq %rcx, 24(%rdi)
    cmpq $1, %rcx
    movl $4, %eax
    sbbq $0, %rax
    movq %rax, (%r8)
    movl $1, %eax
    ret
/* Fixed 3-by-two window, with no stack frame or callee-saved registers. */
.p2align 4
.Lmul_two_fixed_3:
    movq %r8, 32(%rdi)
    movq %rax, %r8
    movq 0(%rsi), %rax
    mulq %r8
    movq %rax, %rcx
    movq %rdx, %r10
    movq 0(%rsi), %rax
    mulq %r9
    addq %rax, %r10
    adcq $0, %rdx
    movq %rdx, %r11
    movq %rcx, 0(%rdi)
    xorl %ecx, %ecx
    movq 8(%rsi), %rax
    mulq %r8
    addq %rax, %r10
    adcq %rdx, %r11
    adcq $0, %rcx
    movq 8(%rsi), %rax
    mulq %r9
    addq %rax, %r11
    adcq %rdx, %rcx
    movq %r10, 8(%rdi)
    xorl %r10d, %r10d
    movq 16(%rsi), %rax
    mulq %r8
    addq %rax, %r11
    adcq %rdx, %rcx
    adcq $0, %r10
    movq 32(%rdi), %r8
    movq 16(%rsi), %rax
    mulq %r9
    addq %rax, %rcx
    adcq %rdx, %r10
    movq %r11, 16(%rdi)
    movq %rcx, 24(%rdi)
    movq %r10, 32(%rdi)
    cmpq $1, %r10
    movl $5, %eax
    sbbq $0, %rax
    movq %rax, (%r8)
    movl $1, %eax
    ret
/* Fixed 6-by-two window, with no stack frame or callee-saved registers. */
.p2align 4
.Lmul_two_fixed_6:
    movq %r8, 56(%rdi)
    movq %rax, %r8
    movq 0(%rsi), %rax
    mulq %r8
    movq %rax, %rcx
    movq %rdx, %r10
    movq 0(%rsi), %rax
    mulq %r9
    addq %rax, %r10
    adcq $0, %rdx
    movq %rdx, %r11
    movq %rcx, 0(%rdi)
    xorl %ecx, %ecx
    movq 8(%rsi), %rax
    mulq %r8
    addq %rax, %r10
    adcq %rdx, %r11
    adcq $0, %rcx
    movq 8(%rsi), %rax
    mulq %r9
    addq %rax, %r11
    adcq %rdx, %rcx
    movq %r10, 8(%rdi)
    xorl %r10d, %r10d
    movq 16(%rsi), %rax
    mulq %r8
    addq %rax, %r11
    adcq %rdx, %rcx
    adcq $0, %r10
    movq 16(%rsi), %rax
    mulq %r9
    addq %rax, %rcx
    adcq %rdx, %r10
    movq %r11, 16(%rdi)
    xorl %r11d, %r11d
    movq 24(%rsi), %rax
    mulq %r8
    addq %rax, %rcx
    adcq %rdx, %r10
    adcq $0, %r11
    movq 24(%rsi), %rax
    mulq %r9
    addq %rax, %r10
    adcq %rdx, %r11
    movq %rcx, 24(%rdi)
    xorl %ecx, %ecx
    movq 32(%rsi), %rax
    mulq %r8
    addq %rax, %r10
    adcq %rdx, %r11
    adcq $0, %rcx
    movq 32(%rsi), %rax
    mulq %r9
    addq %rax, %r11
    adcq %rdx, %rcx
    movq %r10, 32(%rdi)
    xorl %r10d, %r10d
    movq 40(%rsi), %rax
    mulq %r8
    addq %rax, %r11
    adcq %rdx, %rcx
    adcq $0, %r10
    movq 56(%rdi), %r8
    movq 40(%rsi), %rax
    mulq %r9
    addq %rax, %rcx
    adcq %rdx, %r10
    movq %r11, 40(%rdi)
    movq %rcx, 48(%rdi)
    movq %r10, 56(%rdi)
    cmpq $1, %r10
    movl $8, %eax
    sbbq $0, %rax
    movq %rax, (%r8)
    movl $1, %eax
    ret
/* Fixed 7-by-two window, with no stack frame or callee-saved registers. */
.p2align 4
.Lmul_two_fixed_7:
    movq %r8, 64(%rdi)
    movq %rax, %r8
    movq 0(%rsi), %rax
    mulq %r8
    movq %rax, %rcx
    movq %rdx, %r10
    movq 0(%rsi), %rax
    mulq %r9
    addq %rax, %r10
    adcq $0, %rdx
    movq %rdx, %r11
    movq %rcx, 0(%rdi)
    xorl %ecx, %ecx
    movq 8(%rsi), %rax
    mulq %r8
    addq %rax, %r10
    adcq %rdx, %r11
    adcq $0, %rcx
    movq 8(%rsi), %rax
    mulq %r9
    addq %rax, %r11
    adcq %rdx, %rcx
    movq %r10, 8(%rdi)
    xorl %r10d, %r10d
    movq 16(%rsi), %rax
    mulq %r8
    addq %rax, %r11
    adcq %rdx, %rcx
    adcq $0, %r10
    movq 16(%rsi), %rax
    mulq %r9
    addq %rax, %rcx
    adcq %rdx, %r10
    movq %r11, 16(%rdi)
    xorl %r11d, %r11d
    movq 24(%rsi), %rax
    mulq %r8
    addq %rax, %rcx
    adcq %rdx, %r10
    adcq $0, %r11
    movq 24(%rsi), %rax
    mulq %r9
    addq %rax, %r10
    adcq %rdx, %r11
    movq %rcx, 24(%rdi)
    xorl %ecx, %ecx
    movq 32(%rsi), %rax
    mulq %r8
    addq %rax, %r10
    adcq %rdx, %r11
    adcq $0, %rcx
    movq 32(%rsi), %rax
    mulq %r9
    addq %rax, %r11
    adcq %rdx, %rcx
    movq %r10, 32(%rdi)
    xorl %r10d, %r10d
    movq 40(%rsi), %rax
    mulq %r8
    addq %rax, %r11
    adcq %rdx, %rcx
    adcq $0, %r10
    movq 40(%rsi), %rax
    mulq %r9
    addq %rax, %rcx
    adcq %rdx, %r10
    movq %r11, 40(%rdi)
    xorl %r11d, %r11d
    movq 48(%rsi), %rax
    mulq %r8
    addq %rax, %rcx
    adcq %rdx, %r10
    adcq $0, %r11
    movq 64(%rdi), %r8
    movq 48(%rsi), %rax
    mulq %r9
    addq %rax, %r10
    adcq %rdx, %r11
    movq %rcx, 48(%rdi)
    movq %r10, 56(%rdi)
    movq %r11, 64(%rdi)
    cmpq $1, %r11
    movl $9, %eax
    sbbq $0, %rax
    movq %rax, (%r8)
    movl $1, %eax
    ret
/* Fixed 8-by-two window, with no stack frame or callee-saved registers. */
.p2align 4
.Lmul_two_fixed_8:
    movq %r8, 72(%rdi)
    movq %rax, %r8
    movq 0(%rsi), %rax
    mulq %r8
    movq %rax, %rcx
    movq %rdx, %r10
    movq 0(%rsi), %rax
    mulq %r9
    addq %rax, %r10
    adcq $0, %rdx
    movq %rdx, %r11
    movq %rcx, 0(%rdi)
    xorl %ecx, %ecx
    movq 8(%rsi), %rax
    mulq %r8
    addq %rax, %r10
    adcq %rdx, %r11
    adcq $0, %rcx
    movq 8(%rsi), %rax
    mulq %r9
    addq %rax, %r11
    adcq %rdx, %rcx
    movq %r10, 8(%rdi)
    xorl %r10d, %r10d
    movq 16(%rsi), %rax
    mulq %r8
    addq %rax, %r11
    adcq %rdx, %rcx
    adcq $0, %r10
    movq 16(%rsi), %rax
    mulq %r9
    addq %rax, %rcx
    adcq %rdx, %r10
    movq %r11, 16(%rdi)
    xorl %r11d, %r11d
    movq 24(%rsi), %rax
    mulq %r8
    addq %rax, %rcx
    adcq %rdx, %r10
    adcq $0, %r11
    movq 24(%rsi), %rax
    mulq %r9
    addq %rax, %r10
    adcq %rdx, %r11
    movq %rcx, 24(%rdi)
    xorl %ecx, %ecx
    movq 32(%rsi), %rax
    mulq %r8
    addq %rax, %r10
    adcq %rdx, %r11
    adcq $0, %rcx
    movq 32(%rsi), %rax
    mulq %r9
    addq %rax, %r11
    adcq %rdx, %rcx
    movq %r10, 32(%rdi)
    xorl %r10d, %r10d
    movq 40(%rsi), %rax
    mulq %r8
    addq %rax, %r11
    adcq %rdx, %rcx
    adcq $0, %r10
    movq 40(%rsi), %rax
    mulq %r9
    addq %rax, %rcx
    adcq %rdx, %r10
    movq %r11, 40(%rdi)
    xorl %r11d, %r11d
    movq 48(%rsi), %rax
    mulq %r8
    addq %rax, %rcx
    adcq %rdx, %r10
    adcq $0, %r11
    movq 48(%rsi), %rax
    mulq %r9
    addq %rax, %r10
    adcq %rdx, %r11
    movq %rcx, 48(%rdi)
    xorl %ecx, %ecx
    movq 56(%rsi), %rax
    mulq %r8
    addq %rax, %r10
    adcq %rdx, %r11
    adcq $0, %rcx
    movq 72(%rdi), %r8
    movq 56(%rsi), %rax
    mulq %r9
    addq %rax, %r11
    adcq %rdx, %rcx
    movq %r10, 56(%rdi)
    movq %r11, 64(%rdi)
    movq %rcx, 72(%rdi)
    cmpq $1, %rcx
    movl $10, %eax
    sbbq $0, %rax
    movq %rax, (%r8)
    movl $1, %eax
    ret
/* Fixed 4-by-two window, with no stack frame or callee-saved registers. */
.p2align 4
.Lmul_two_fixed_4:
    movq %r8, 40(%rdi)
    movq %rax, %r8
    movq 0(%rsi), %rax
    mulq %r8
    movq %rax, %rcx
    movq %rdx, %r10
    movq 0(%rsi), %rax
    mulq %r9
    addq %rax, %r10
    adcq $0, %rdx
    movq %rdx, %r11
    movq %rcx, 0(%rdi)
    xorl %ecx, %ecx
    movq 8(%rsi), %rax
    mulq %r8
    addq %rax, %r10
    adcq %rdx, %r11
    adcq $0, %rcx
    movq 8(%rsi), %rax
    mulq %r9
    addq %rax, %r11
    adcq %rdx, %rcx
    movq %r10, 8(%rdi)
    xorl %r10d, %r10d
    movq 16(%rsi), %rax
    mulq %r8
    addq %rax, %r11
    adcq %rdx, %rcx
    adcq $0, %r10
    movq 16(%rsi), %rax
    mulq %r9
    addq %rax, %rcx
    adcq %rdx, %r10
    movq %r11, 16(%rdi)
    xorl %r11d, %r11d
    movq 24(%rsi), %rax
    mulq %r8
    addq %rax, %rcx
    adcq %rdx, %r10
    adcq $0, %r11
    movq 40(%rdi), %r8
    movq 24(%rsi), %rax
    mulq %r9
    addq %rax, %r10
    adcq %rdx, %r11
    movq %rcx, 24(%rdi)
    movq %r10, 32(%rdi)
    movq %r11, 40(%rdi)
    cmpq $1, %r11
    movl $6, %eax
    sbbq $0, %rax
    movq %rax, (%r8)
    movl $1, %eax
    ret
/* Fixed 5-by-two window, with no stack frame or callee-saved registers. */
.p2align 4
.Lmul_two_fixed_5:
    movq %r8, 48(%rdi)
    movq %rax, %r8
    movq 0(%rsi), %rax
    mulq %r8
    movq %rax, %rcx
    movq %rdx, %r10
    movq 0(%rsi), %rax
    mulq %r9
    addq %rax, %r10
    adcq $0, %rdx
    movq %rdx, %r11
    movq %rcx, 0(%rdi)
    xorl %ecx, %ecx
    movq 8(%rsi), %rax
    mulq %r8
    addq %rax, %r10
    adcq %rdx, %r11
    adcq $0, %rcx
    movq 8(%rsi), %rax
    mulq %r9
    addq %rax, %r11
    adcq %rdx, %rcx
    movq %r10, 8(%rdi)
    xorl %r10d, %r10d
    movq 16(%rsi), %rax
    mulq %r8
    addq %rax, %r11
    adcq %rdx, %rcx
    adcq $0, %r10
    movq 16(%rsi), %rax
    mulq %r9
    addq %rax, %rcx
    adcq %rdx, %r10
    movq %r11, 16(%rdi)
    xorl %r11d, %r11d
    movq 24(%rsi), %rax
    mulq %r8
    addq %rax, %rcx
    adcq %rdx, %r10
    adcq $0, %r11
    movq 24(%rsi), %rax
    mulq %r9
    addq %rax, %r10
    adcq %rdx, %r11
    movq %rcx, 24(%rdi)
    xorl %ecx, %ecx
    movq 32(%rsi), %rax
    mulq %r8
    addq %rax, %r10
    adcq %rdx, %r11
    adcq $0, %rcx
    movq 48(%rdi), %r8
    movq 32(%rsi), %rax
    mulq %r9
    addq %rax, %r11
    adcq %rdx, %rcx
    movq %r10, 32(%rdi)
    movq %r11, 40(%rdi)
    movq %rcx, 48(%rdi)
    cmpq $1, %rcx
    movl $7, %eax
    sbbq $0, %rax
    movq %rax, (%r8)
    movl $1, %eax
    ret
/* Nine- and ten-word products retain caller-saved state only. */
.p2align 4
.Lmul_two_fixed_9:
    movq %r8, 80(%rdi)
    movq %rax, %r8
    movq 0(%rsi), %rax
    mulq %r8
    movq %rax, %rcx
    movq %rdx, %r10
    movq 0(%rsi), %rax
    mulq %r9
    addq %rax, %r10
    adcq $0, %rdx
    movq %rdx, %r11
    movq %rcx, 0(%rdi)
    xorl %ecx, %ecx
    movq 8(%rsi), %rax
    mulq %r8
    addq %rax, %r10
    adcq %rdx, %r11
    adcq $0, %rcx
    movq 8(%rsi), %rax
    mulq %r9
    addq %rax, %r11
    adcq %rdx, %rcx
    movq %r10, 8(%rdi)
    xorl %r10d, %r10d
    movq 16(%rsi), %rax
    mulq %r8
    addq %rax, %r11
    adcq %rdx, %rcx
    adcq $0, %r10
    movq 16(%rsi), %rax
    mulq %r9
    addq %rax, %rcx
    adcq %rdx, %r10
    movq %r11, 16(%rdi)
    xorl %r11d, %r11d
    movq 24(%rsi), %rax
    mulq %r8
    addq %rax, %rcx
    adcq %rdx, %r10
    adcq $0, %r11
    movq 24(%rsi), %rax
    mulq %r9
    addq %rax, %r10
    adcq %rdx, %r11
    movq %rcx, 24(%rdi)
    xorl %ecx, %ecx
    movq 32(%rsi), %rax
    mulq %r8
    addq %rax, %r10
    adcq %rdx, %r11
    adcq $0, %rcx
    movq 32(%rsi), %rax
    mulq %r9
    addq %rax, %r11
    adcq %rdx, %rcx
    movq %r10, 32(%rdi)
    xorl %r10d, %r10d
    movq 40(%rsi), %rax
    mulq %r8
    addq %rax, %r11
    adcq %rdx, %rcx
    adcq $0, %r10
    movq 40(%rsi), %rax
    mulq %r9
    addq %rax, %rcx
    adcq %rdx, %r10
    movq %r11, 40(%rdi)
    xorl %r11d, %r11d
    movq 48(%rsi), %rax
    mulq %r8
    addq %rax, %rcx
    adcq %rdx, %r10
    adcq $0, %r11
    movq 48(%rsi), %rax
    mulq %r9
    addq %rax, %r10
    adcq %rdx, %r11
    movq %rcx, 48(%rdi)
    xorl %ecx, %ecx
    movq 56(%rsi), %rax
    mulq %r8
    addq %rax, %r10
    adcq %rdx, %r11
    adcq $0, %rcx
    movq 56(%rsi), %rax
    mulq %r9
    addq %rax, %r11
    adcq %rdx, %rcx
    movq %r10, 56(%rdi)
    xorl %r10d, %r10d
    movq 64(%rsi), %rax
    mulq %r8
    addq %rax, %r11
    adcq %rdx, %rcx
    adcq $0, %r10
    movq 80(%rdi), %r8
    movq 64(%rsi), %rax
    mulq %r9
    addq %rax, %rcx
    adcq %rdx, %r10
    movq %r11, 64(%rdi)
    movq %rcx, 72(%rdi)
    movq %r10, 80(%rdi)
    cmpq $1, %r10
    movl $11, %eax
    sbbq $0, %rax
    movq %rax, (%r8)
    movl $1, %eax
    ret
.p2align 4
.Lmul_two_fixed_10:
    movq %r8, 88(%rdi)
    movq %rax, %r8
    movq 0(%rsi), %rax
    mulq %r8
    movq %rax, %rcx
    movq %rdx, %r10
    movq 0(%rsi), %rax
    mulq %r9
    addq %rax, %r10
    adcq $0, %rdx
    movq %rdx, %r11
    movq %rcx, 0(%rdi)
    xorl %ecx, %ecx
    movq 8(%rsi), %rax
    mulq %r8
    addq %rax, %r10
    adcq %rdx, %r11
    adcq $0, %rcx
    movq 8(%rsi), %rax
    mulq %r9
    addq %rax, %r11
    adcq %rdx, %rcx
    movq %r10, 8(%rdi)
    xorl %r10d, %r10d
    movq 16(%rsi), %rax
    mulq %r8
    addq %rax, %r11
    adcq %rdx, %rcx
    adcq $0, %r10
    movq 16(%rsi), %rax
    mulq %r9
    addq %rax, %rcx
    adcq %rdx, %r10
    movq %r11, 16(%rdi)
    xorl %r11d, %r11d
    movq 24(%rsi), %rax
    mulq %r8
    addq %rax, %rcx
    adcq %rdx, %r10
    adcq $0, %r11
    movq 24(%rsi), %rax
    mulq %r9
    addq %rax, %r10
    adcq %rdx, %r11
    movq %rcx, 24(%rdi)
    xorl %ecx, %ecx
    movq 32(%rsi), %rax
    mulq %r8
    addq %rax, %r10
    adcq %rdx, %r11
    adcq $0, %rcx
    movq 32(%rsi), %rax
    mulq %r9
    addq %rax, %r11
    adcq %rdx, %rcx
    movq %r10, 32(%rdi)
    xorl %r10d, %r10d
    movq 40(%rsi), %rax
    mulq %r8
    addq %rax, %r11
    adcq %rdx, %rcx
    adcq $0, %r10
    movq 40(%rsi), %rax
    mulq %r9
    addq %rax, %rcx
    adcq %rdx, %r10
    movq %r11, 40(%rdi)
    xorl %r11d, %r11d
    movq 48(%rsi), %rax
    mulq %r8
    addq %rax, %rcx
    adcq %rdx, %r10
    adcq $0, %r11
    movq 48(%rsi), %rax
    mulq %r9
    addq %rax, %r10
    adcq %rdx, %r11
    movq %rcx, 48(%rdi)
    xorl %ecx, %ecx
    movq 56(%rsi), %rax
    mulq %r8
    addq %rax, %r10
    adcq %rdx, %r11
    adcq $0, %rcx
    movq 56(%rsi), %rax
    mulq %r9
    addq %rax, %r11
    adcq %rdx, %rcx
    movq %r10, 56(%rdi)
    xorl %r10d, %r10d
    movq 64(%rsi), %rax
    mulq %r8
    addq %rax, %r11
    adcq %rdx, %rcx
    adcq $0, %r10
    movq 64(%rsi), %rax
    mulq %r9
    addq %rax, %rcx
    adcq %rdx, %r10
    movq %r11, 64(%rdi)
    xorl %r11d, %r11d
    movq 72(%rsi), %rax
    mulq %r8
    addq %rax, %rcx
    adcq %rdx, %r10
    adcq $0, %r11
    movq 88(%rdi), %r8
    movq 72(%rsi), %rax
    mulq %r9
    addq %rax, %r10
    adcq %rdx, %r11
    movq %rcx, 72(%rdi)
    movq %r10, 80(%rdi)
    movq %r11, 88(%rdi)
    cmpq $1, %r11
    movl $12, %eax
    sbbq $0, %rax
    movq %rax, (%r8)
    movl $1, %eax
    ret
/* Two fixed half-windows remove variable count, stride and end-pointer state. */
.p2align 4
.Lmul_two_fixed_11:
    pushq %r12
    .cfi_adjust_cfa_offset 8
    .cfi_offset %r12, -16
    pushq %r13
    .cfi_adjust_cfa_offset 8
    .cfi_offset %r13, -24
    pushq %r14
    .cfi_adjust_cfa_offset 8
    .cfi_offset %r14, -32
    movq %r8, 96(%rdi)
    movq %rax, %r8
    movq 0(%rsi), %rax
    mulq %r8
    movq %rax, %rcx
    movq %rdx, %r10
    movq 0(%rsi), %rax
    mulq %r9
    addq %rax, %r10
    adcq $0, %rdx
    movq %rdx, %r11
    movq %rcx, 0(%rdi)
    movq 40(%rsi), %rax
    mulq %r8
    movq %rax, %r12
    movq %rdx, %r13
    movq 40(%rsi), %rax
    mulq %r9
    addq %rax, %r13
    adcq $0, %rdx
    movq %rdx, %r14
    movq %r12, 40(%rdi)
    xorl %ecx, %ecx
    movq 8(%rsi), %rax
    mulq %r8
    addq %rax, %r10
    adcq %rdx, %r11
    adcq $0, %rcx
    xorl %r12d, %r12d
    movq 48(%rsi), %rax
    mulq %r8
    addq %rax, %r13
    adcq %rdx, %r14
    adcq $0, %r12
    movq 8(%rsi), %rax
    mulq %r9
    addq %rax, %r11
    adcq %rdx, %rcx
    movq %r10, 8(%rdi)
    movq 48(%rsi), %rax
    mulq %r9
    addq %rax, %r14
    adcq %rdx, %r12
    movq %r13, 48(%rdi)
    xorl %r10d, %r10d
    movq 16(%rsi), %rax
    mulq %r8
    addq %rax, %r11
    adcq %rdx, %rcx
    adcq $0, %r10
    xorl %r13d, %r13d
    movq 56(%rsi), %rax
    mulq %r8
    addq %rax, %r14
    adcq %rdx, %r12
    adcq $0, %r13
    movq 16(%rsi), %rax
    mulq %r9
    addq %rax, %rcx
    adcq %rdx, %r10
    movq %r11, 16(%rdi)
    movq 56(%rsi), %rax
    mulq %r9
    addq %rax, %r12
    adcq %rdx, %r13
    movq %r14, 56(%rdi)
    xorl %r11d, %r11d
    movq 24(%rsi), %rax
    mulq %r8
    addq %rax, %rcx
    adcq %rdx, %r10
    adcq $0, %r11
    xorl %r14d, %r14d
    movq 64(%rsi), %rax
    mulq %r8
    addq %rax, %r12
    adcq %rdx, %r13
    adcq $0, %r14
    movq 24(%rsi), %rax
    mulq %r9
    addq %rax, %r10
    adcq %rdx, %r11
    movq %rcx, 24(%rdi)
    movq 64(%rsi), %rax
    mulq %r9
    addq %rax, %r13
    adcq %rdx, %r14
    movq %r12, 64(%rdi)
    xorl %ecx, %ecx
    movq 32(%rsi), %rax
    mulq %r8
    addq %rax, %r10
    adcq %rdx, %r11
    adcq $0, %rcx
    xorl %r12d, %r12d
    movq 72(%rsi), %rax
    mulq %r8
    addq %rax, %r13
    adcq %rdx, %r14
    adcq $0, %r12
    movq 32(%rsi), %rax
    mulq %r9
    addq %rax, %r11
    adcq %rdx, %rcx
    movq %r10, 32(%rdi)
    movq 72(%rsi), %rax
    mulq %r9
    addq %rax, %r14
    adcq %rdx, %r12
    movq %r13, 72(%rdi)
    xorl %r13d, %r13d
    movq 80(%rsi), %rax
    mulq %r8
    addq %rax, %r14
    adcq %rdx, %r12
    adcq $0, %r13
    movq 96(%rdi), %r8
    movq 80(%rsi), %rax
    mulq %r9
    addq %rax, %r12
    adcq %rdx, %r13
    movq %r14, 80(%rdi)
    movq %r12, 88(%rdi)
    movq %r13, 96(%rdi)
    addq %r11, 40(%rdi)
    adcq %rcx, 48(%rdi)
    jnc .Lmul_two_fixed_11_done
    leaq 56(%rdi), %rax
    leaq 104(%rdi), %rdx
.Lmul_two_fixed_11_carry:
    addq $1, (%rax)
    jnc .Lmul_two_fixed_11_done
    addq $8, %rax
    cmpq %rdx, %rax
    jb .Lmul_two_fixed_11_carry
.Lmul_two_fixed_11_done:
    cmpq $1, 96(%rdi)
    movl $13, %eax
    sbbq $0, %rax
    movq %rax, (%r8)
    movl $1, %eax
    popq %r14
    .cfi_restore %r14
    .cfi_adjust_cfa_offset -8
    popq %r13
    .cfi_restore %r13
    .cfi_adjust_cfa_offset -8
    popq %r12
    .cfi_restore %r12
    .cfi_adjust_cfa_offset -8
    ret
/* Two fixed half-windows remove variable count, stride and end-pointer state. */
.p2align 4
.Lmul_two_fixed_12:
    pushq %r12
    .cfi_adjust_cfa_offset 8
    .cfi_offset %r12, -16
    pushq %r13
    .cfi_adjust_cfa_offset 8
    .cfi_offset %r13, -24
    pushq %r14
    .cfi_adjust_cfa_offset 8
    .cfi_offset %r14, -32
    movq %r8, 104(%rdi)
    movq %rax, %r8
    movq 0(%rsi), %rax
    mulq %r8
    movq %rax, %rcx
    movq %rdx, %r10
    movq 0(%rsi), %rax
    mulq %r9
    addq %rax, %r10
    adcq $0, %rdx
    movq %rdx, %r11
    movq %rcx, 0(%rdi)
    movq 48(%rsi), %rax
    mulq %r8
    movq %rax, %r12
    movq %rdx, %r13
    movq 48(%rsi), %rax
    mulq %r9
    addq %rax, %r13
    adcq $0, %rdx
    movq %rdx, %r14
    movq %r12, 48(%rdi)
    xorl %ecx, %ecx
    movq 8(%rsi), %rax
    mulq %r8
    addq %rax, %r10
    adcq %rdx, %r11
    adcq $0, %rcx
    xorl %r12d, %r12d
    movq 56(%rsi), %rax
    mulq %r8
    addq %rax, %r13
    adcq %rdx, %r14
    adcq $0, %r12
    movq 8(%rsi), %rax
    mulq %r9
    addq %rax, %r11
    adcq %rdx, %rcx
    movq %r10, 8(%rdi)
    movq 56(%rsi), %rax
    mulq %r9
    addq %rax, %r14
    adcq %rdx, %r12
    movq %r13, 56(%rdi)
    xorl %r10d, %r10d
    movq 16(%rsi), %rax
    mulq %r8
    addq %rax, %r11
    adcq %rdx, %rcx
    adcq $0, %r10
    xorl %r13d, %r13d
    movq 64(%rsi), %rax
    mulq %r8
    addq %rax, %r14
    adcq %rdx, %r12
    adcq $0, %r13
    movq 16(%rsi), %rax
    mulq %r9
    addq %rax, %rcx
    adcq %rdx, %r10
    movq %r11, 16(%rdi)
    movq 64(%rsi), %rax
    mulq %r9
    addq %rax, %r12
    adcq %rdx, %r13
    movq %r14, 64(%rdi)
    xorl %r11d, %r11d
    movq 24(%rsi), %rax
    mulq %r8
    addq %rax, %rcx
    adcq %rdx, %r10
    adcq $0, %r11
    xorl %r14d, %r14d
    movq 72(%rsi), %rax
    mulq %r8
    addq %rax, %r12
    adcq %rdx, %r13
    adcq $0, %r14
    movq 24(%rsi), %rax
    mulq %r9
    addq %rax, %r10
    adcq %rdx, %r11
    movq %rcx, 24(%rdi)
    movq 72(%rsi), %rax
    mulq %r9
    addq %rax, %r13
    adcq %rdx, %r14
    movq %r12, 72(%rdi)
    xorl %ecx, %ecx
    movq 32(%rsi), %rax
    mulq %r8
    addq %rax, %r10
    adcq %rdx, %r11
    adcq $0, %rcx
    xorl %r12d, %r12d
    movq 80(%rsi), %rax
    mulq %r8
    addq %rax, %r13
    adcq %rdx, %r14
    adcq $0, %r12
    movq 32(%rsi), %rax
    mulq %r9
    addq %rax, %r11
    adcq %rdx, %rcx
    movq %r10, 32(%rdi)
    movq 80(%rsi), %rax
    mulq %r9
    addq %rax, %r14
    adcq %rdx, %r12
    movq %r13, 80(%rdi)
    xorl %r10d, %r10d
    movq 40(%rsi), %rax
    mulq %r8
    addq %rax, %r11
    adcq %rdx, %rcx
    adcq $0, %r10
    xorl %r13d, %r13d
    movq 88(%rsi), %rax
    mulq %r8
    addq %rax, %r14
    adcq %rdx, %r12
    adcq $0, %r13
    movq 104(%rdi), %r8
    movq 40(%rsi), %rax
    mulq %r9
    addq %rax, %rcx
    adcq %rdx, %r10
    movq %r11, 40(%rdi)
    movq 88(%rsi), %rax
    mulq %r9
    addq %rax, %r12
    adcq %rdx, %r13
    movq %r14, 88(%rdi)
    movq %r12, 96(%rdi)
    movq %r13, 104(%rdi)
    addq %rcx, 48(%rdi)
    adcq %r10, 56(%rdi)
    jnc .Lmul_two_fixed_12_done
    leaq 64(%rdi), %rax
    leaq 112(%rdi), %rdx
.Lmul_two_fixed_12_carry:
    addq $1, (%rax)
    jnc .Lmul_two_fixed_12_done
    addq $8, %rax
    cmpq %rdx, %rax
    jb .Lmul_two_fixed_12_carry
.Lmul_two_fixed_12_done:
    cmpq $1, 104(%rdi)
    movl $14, %eax
    sbbq $0, %rax
    movq %rax, (%r8)
    movl $1, %eax
    popq %r14
    .cfi_restore %r14
    .cfi_adjust_cfa_offset -8
    popq %r13
    .cfi_restore %r13
    .cfi_adjust_cfa_offset -8
    popq %r12
    .cfi_restore %r12
    .cfi_adjust_cfa_offset -8
    ret
/* Two fixed half-windows retain independent carries without loop/count state. */
.p2align 4
.Lmul_two_fixed_13:
    endbr64
    pushq %r12
    .cfi_adjust_cfa_offset 8
    .cfi_offset %r12, -16
    pushq %r13
    .cfi_adjust_cfa_offset 8
    .cfi_offset %r13, -24
    pushq %r14
    .cfi_adjust_cfa_offset 8
    .cfi_offset %r14, -32
    movq %r8, 112(%rdi)
    movq %rax, %r8
    movq 0(%rsi), %rax
    mulq %r8
    movq %rax, %rcx
    movq %rdx, %r10
    movq 0(%rsi), %rax
    mulq %r9
    addq %rax, %r10
    adcq $0, %rdx
    movq %rdx, %r11
    movq %rcx, 0(%rdi)
    movq 48(%rsi), %rax
    mulq %r8
    movq %rax, %r12
    movq %rdx, %r13
    movq 48(%rsi), %rax
    mulq %r9
    addq %rax, %r13
    adcq $0, %rdx
    movq %rdx, %r14
    movq %r12, 48(%rdi)
    xorl %ecx, %ecx
    movq 8(%rsi), %rax
    mulq %r8
    addq %rax, %r10
    adcq %rdx, %r11
    adcq $0, %rcx
    xorl %r12d, %r12d
    movq 56(%rsi), %rax
    mulq %r8
    addq %rax, %r13
    adcq %rdx, %r14
    adcq $0, %r12
    movq 8(%rsi), %rax
    mulq %r9
    addq %rax, %r11
    adcq %rdx, %rcx
    movq %r10, 8(%rdi)
    movq 56(%rsi), %rax
    mulq %r9
    addq %rax, %r14
    adcq %rdx, %r12
    movq %r13, 56(%rdi)
    xorl %r10d, %r10d
    movq 16(%rsi), %rax
    mulq %r8
    addq %rax, %r11
    adcq %rdx, %rcx
    adcq $0, %r10
    xorl %r13d, %r13d
    movq 64(%rsi), %rax
    mulq %r8
    addq %rax, %r14
    adcq %rdx, %r12
    adcq $0, %r13
    movq 16(%rsi), %rax
    mulq %r9
    addq %rax, %rcx
    adcq %rdx, %r10
    movq %r11, 16(%rdi)
    movq 64(%rsi), %rax
    mulq %r9
    addq %rax, %r12
    adcq %rdx, %r13
    movq %r14, 64(%rdi)
    xorl %r11d, %r11d
    movq 24(%rsi), %rax
    mulq %r8
    addq %rax, %rcx
    adcq %rdx, %r10
    adcq $0, %r11
    xorl %r14d, %r14d
    movq 72(%rsi), %rax
    mulq %r8
    addq %rax, %r12
    adcq %rdx, %r13
    adcq $0, %r14
    movq 24(%rsi), %rax
    mulq %r9
    addq %rax, %r10
    adcq %rdx, %r11
    movq %rcx, 24(%rdi)
    movq 72(%rsi), %rax
    mulq %r9
    addq %rax, %r13
    adcq %rdx, %r14
    movq %r12, 72(%rdi)
    xorl %ecx, %ecx
    movq 32(%rsi), %rax
    mulq %r8
    addq %rax, %r10
    adcq %rdx, %r11
    adcq $0, %rcx
    xorl %r12d, %r12d
    movq 80(%rsi), %rax
    mulq %r8
    addq %rax, %r13
    adcq %rdx, %r14
    adcq $0, %r12
    movq 32(%rsi), %rax
    mulq %r9
    addq %rax, %r11
    adcq %rdx, %rcx
    movq %r10, 32(%rdi)
    movq 80(%rsi), %rax
    mulq %r9
    addq %rax, %r14
    adcq %rdx, %r12
    movq %r13, 80(%rdi)
    xorl %r10d, %r10d
    movq 40(%rsi), %rax
    mulq %r8
    addq %rax, %r11
    adcq %rdx, %rcx
    adcq $0, %r10
    xorl %r13d, %r13d
    movq 88(%rsi), %rax
    mulq %r8
    addq %rax, %r14
    adcq %rdx, %r12
    adcq $0, %r13
    movq 40(%rsi), %rax
    mulq %r9
    addq %rax, %rcx
    adcq %rdx, %r10
    movq %r11, 40(%rdi)
    movq 88(%rsi), %rax
    mulq %r9
    addq %rax, %r12
    adcq %rdx, %r13
    movq %r14, 88(%rdi)
    xorl %r14d, %r14d
    movq 96(%rsi), %rax
    mulq %r8
    addq %rax, %r12
    adcq %rdx, %r13
    adcq $0, %r14
    movq 96(%rsi), %rax
    mulq %r9
    addq %rax, %r13
    adcq %rdx, %r14
    movq %r12, 96(%rdi)
    movq 112(%rdi), %r8
    movq %r13, 104(%rdi)
    movq %r14, 112(%rdi)
    addq %rcx, 48(%rdi)
    adcq %r10, 56(%rdi)
    jnc .Lmul_two_fixed_13_done
    leaq 64(%rdi), %rax
    leaq 120(%rdi), %rdx
.Lmul_two_fixed_13_carry:
    addq $1, (%rax)
    jnc .Lmul_two_fixed_13_done
    addq $8, %rax
    cmpq %rdx, %rax
    jb .Lmul_two_fixed_13_carry
.Lmul_two_fixed_13_done:
    cmpq $1, 112(%rdi)
    movl $15, %eax
    sbbq $0, %rax
    movq %rax, (%r8)
    movl $1, %eax
    popq %r14
    .cfi_restore %r14
    .cfi_adjust_cfa_offset -8
    popq %r13
    .cfi_restore %r13
    .cfi_adjust_cfa_offset -8
    popq %r12
    .cfi_restore %r12
    .cfi_adjust_cfa_offset -8
    ret
/* Two fixed half-windows retain independent carries without loop/count state. */
.p2align 4
.Lmul_two_fixed_14:
    endbr64
    pushq %r12
    .cfi_adjust_cfa_offset 8
    .cfi_offset %r12, -16
    pushq %r13
    .cfi_adjust_cfa_offset 8
    .cfi_offset %r13, -24
    pushq %r14
    .cfi_adjust_cfa_offset 8
    .cfi_offset %r14, -32
    movq %r8, 120(%rdi)
    movq %rax, %r8
    movq 0(%rsi), %rax
    mulq %r8
    movq %rax, %rcx
    movq %rdx, %r10
    movq 0(%rsi), %rax
    mulq %r9
    addq %rax, %r10
    adcq $0, %rdx
    movq %rdx, %r11
    movq %rcx, 0(%rdi)
    movq 56(%rsi), %rax
    mulq %r8
    movq %rax, %r12
    movq %rdx, %r13
    movq 56(%rsi), %rax
    mulq %r9
    addq %rax, %r13
    adcq $0, %rdx
    movq %rdx, %r14
    movq %r12, 56(%rdi)
    xorl %ecx, %ecx
    movq 8(%rsi), %rax
    mulq %r8
    addq %rax, %r10
    adcq %rdx, %r11
    adcq $0, %rcx
    xorl %r12d, %r12d
    movq 64(%rsi), %rax
    mulq %r8
    addq %rax, %r13
    adcq %rdx, %r14
    adcq $0, %r12
    movq 8(%rsi), %rax
    mulq %r9
    addq %rax, %r11
    adcq %rdx, %rcx
    movq %r10, 8(%rdi)
    movq 64(%rsi), %rax
    mulq %r9
    addq %rax, %r14
    adcq %rdx, %r12
    movq %r13, 64(%rdi)
    xorl %r10d, %r10d
    movq 16(%rsi), %rax
    mulq %r8
    addq %rax, %r11
    adcq %rdx, %rcx
    adcq $0, %r10
    xorl %r13d, %r13d
    movq 72(%rsi), %rax
    mulq %r8
    addq %rax, %r14
    adcq %rdx, %r12
    adcq $0, %r13
    movq 16(%rsi), %rax
    mulq %r9
    addq %rax, %rcx
    adcq %rdx, %r10
    movq %r11, 16(%rdi)
    movq 72(%rsi), %rax
    mulq %r9
    addq %rax, %r12
    adcq %rdx, %r13
    movq %r14, 72(%rdi)
    xorl %r11d, %r11d
    movq 24(%rsi), %rax
    mulq %r8
    addq %rax, %rcx
    adcq %rdx, %r10
    adcq $0, %r11
    xorl %r14d, %r14d
    movq 80(%rsi), %rax
    mulq %r8
    addq %rax, %r12
    adcq %rdx, %r13
    adcq $0, %r14
    movq 24(%rsi), %rax
    mulq %r9
    addq %rax, %r10
    adcq %rdx, %r11
    movq %rcx, 24(%rdi)
    movq 80(%rsi), %rax
    mulq %r9
    addq %rax, %r13
    adcq %rdx, %r14
    movq %r12, 80(%rdi)
    xorl %ecx, %ecx
    movq 32(%rsi), %rax
    mulq %r8
    addq %rax, %r10
    adcq %rdx, %r11
    adcq $0, %rcx
    xorl %r12d, %r12d
    movq 88(%rsi), %rax
    mulq %r8
    addq %rax, %r13
    adcq %rdx, %r14
    adcq $0, %r12
    movq 32(%rsi), %rax
    mulq %r9
    addq %rax, %r11
    adcq %rdx, %rcx
    movq %r10, 32(%rdi)
    movq 88(%rsi), %rax
    mulq %r9
    addq %rax, %r14
    adcq %rdx, %r12
    movq %r13, 88(%rdi)
    xorl %r10d, %r10d
    movq 40(%rsi), %rax
    mulq %r8
    addq %rax, %r11
    adcq %rdx, %rcx
    adcq $0, %r10
    xorl %r13d, %r13d
    movq 96(%rsi), %rax
    mulq %r8
    addq %rax, %r14
    adcq %rdx, %r12
    adcq $0, %r13
    movq 40(%rsi), %rax
    mulq %r9
    addq %rax, %rcx
    adcq %rdx, %r10
    movq %r11, 40(%rdi)
    movq 96(%rsi), %rax
    mulq %r9
    addq %rax, %r12
    adcq %rdx, %r13
    movq %r14, 96(%rdi)
    xorl %r11d, %r11d
    movq 48(%rsi), %rax
    mulq %r8
    addq %rax, %rcx
    adcq %rdx, %r10
    adcq $0, %r11
    xorl %r14d, %r14d
    movq 104(%rsi), %rax
    mulq %r8
    addq %rax, %r12
    adcq %rdx, %r13
    adcq $0, %r14
    movq 48(%rsi), %rax
    mulq %r9
    addq %rax, %r10
    adcq %rdx, %r11
    movq %rcx, 48(%rdi)
    movq 104(%rsi), %rax
    mulq %r9
    addq %rax, %r13
    adcq %rdx, %r14
    movq %r12, 104(%rdi)
    movq 120(%rdi), %r8
    movq %r13, 112(%rdi)
    movq %r14, 120(%rdi)
    addq %r10, 56(%rdi)
    adcq %r11, 64(%rdi)
    jnc .Lmul_two_fixed_14_done
    leaq 72(%rdi), %rax
    leaq 128(%rdi), %rdx
.Lmul_two_fixed_14_carry:
    addq $1, (%rax)
    jnc .Lmul_two_fixed_14_done
    addq $8, %rax
    cmpq %rdx, %rax
    jb .Lmul_two_fixed_14_carry
.Lmul_two_fixed_14_done:
    cmpq $1, 120(%rdi)
    movl $16, %eax
    sbbq $0, %rax
    movq %rax, (%r8)
    movl $1, %eax
    popq %r14
    .cfi_restore %r14
    .cfi_adjust_cfa_offset -8
    popq %r13
    .cfi_restore %r13
    .cfi_adjust_cfa_offset -8
    popq %r12
    .cfi_restore %r12
    .cfi_adjust_cfa_offset -8
    ret
/* Two fixed half-windows retain independent carries without loop/count state. */
.p2align 4
.Lmul_two_fixed_15:
    endbr64
    pushq %r12
    .cfi_adjust_cfa_offset 8
    .cfi_offset %r12, -16
    pushq %r13
    .cfi_adjust_cfa_offset 8
    .cfi_offset %r13, -24
    pushq %r14
    .cfi_adjust_cfa_offset 8
    .cfi_offset %r14, -32
    movq %r8, 128(%rdi)
    movq %rax, %r8
    movq 0(%rsi), %rax
    mulq %r8
    movq %rax, %rcx
    movq %rdx, %r10
    movq 0(%rsi), %rax
    mulq %r9
    addq %rax, %r10
    adcq $0, %rdx
    movq %rdx, %r11
    movq %rcx, 0(%rdi)
    movq 56(%rsi), %rax
    mulq %r8
    movq %rax, %r12
    movq %rdx, %r13
    movq 56(%rsi), %rax
    mulq %r9
    addq %rax, %r13
    adcq $0, %rdx
    movq %rdx, %r14
    movq %r12, 56(%rdi)
    xorl %ecx, %ecx
    movq 8(%rsi), %rax
    mulq %r8
    addq %rax, %r10
    adcq %rdx, %r11
    adcq $0, %rcx
    xorl %r12d, %r12d
    movq 64(%rsi), %rax
    mulq %r8
    addq %rax, %r13
    adcq %rdx, %r14
    adcq $0, %r12
    movq 8(%rsi), %rax
    mulq %r9
    addq %rax, %r11
    adcq %rdx, %rcx
    movq %r10, 8(%rdi)
    movq 64(%rsi), %rax
    mulq %r9
    addq %rax, %r14
    adcq %rdx, %r12
    movq %r13, 64(%rdi)
    xorl %r10d, %r10d
    movq 16(%rsi), %rax
    mulq %r8
    addq %rax, %r11
    adcq %rdx, %rcx
    adcq $0, %r10
    xorl %r13d, %r13d
    movq 72(%rsi), %rax
    mulq %r8
    addq %rax, %r14
    adcq %rdx, %r12
    adcq $0, %r13
    movq 16(%rsi), %rax
    mulq %r9
    addq %rax, %rcx
    adcq %rdx, %r10
    movq %r11, 16(%rdi)
    movq 72(%rsi), %rax
    mulq %r9
    addq %rax, %r12
    adcq %rdx, %r13
    movq %r14, 72(%rdi)
    xorl %r11d, %r11d
    movq 24(%rsi), %rax
    mulq %r8
    addq %rax, %rcx
    adcq %rdx, %r10
    adcq $0, %r11
    xorl %r14d, %r14d
    movq 80(%rsi), %rax
    mulq %r8
    addq %rax, %r12
    adcq %rdx, %r13
    adcq $0, %r14
    movq 24(%rsi), %rax
    mulq %r9
    addq %rax, %r10
    adcq %rdx, %r11
    movq %rcx, 24(%rdi)
    movq 80(%rsi), %rax
    mulq %r9
    addq %rax, %r13
    adcq %rdx, %r14
    movq %r12, 80(%rdi)
    xorl %ecx, %ecx
    movq 32(%rsi), %rax
    mulq %r8
    addq %rax, %r10
    adcq %rdx, %r11
    adcq $0, %rcx
    xorl %r12d, %r12d
    movq 88(%rsi), %rax
    mulq %r8
    addq %rax, %r13
    adcq %rdx, %r14
    adcq $0, %r12
    movq 32(%rsi), %rax
    mulq %r9
    addq %rax, %r11
    adcq %rdx, %rcx
    movq %r10, 32(%rdi)
    movq 88(%rsi), %rax
    mulq %r9
    addq %rax, %r14
    adcq %rdx, %r12
    movq %r13, 88(%rdi)
    xorl %r10d, %r10d
    movq 40(%rsi), %rax
    mulq %r8
    addq %rax, %r11
    adcq %rdx, %rcx
    adcq $0, %r10
    xorl %r13d, %r13d
    movq 96(%rsi), %rax
    mulq %r8
    addq %rax, %r14
    adcq %rdx, %r12
    adcq $0, %r13
    movq 40(%rsi), %rax
    mulq %r9
    addq %rax, %rcx
    adcq %rdx, %r10
    movq %r11, 40(%rdi)
    movq 96(%rsi), %rax
    mulq %r9
    addq %rax, %r12
    adcq %rdx, %r13
    movq %r14, 96(%rdi)
    xorl %r11d, %r11d
    movq 48(%rsi), %rax
    mulq %r8
    addq %rax, %rcx
    adcq %rdx, %r10
    adcq $0, %r11
    xorl %r14d, %r14d
    movq 104(%rsi), %rax
    mulq %r8
    addq %rax, %r12
    adcq %rdx, %r13
    adcq $0, %r14
    movq 48(%rsi), %rax
    mulq %r9
    addq %rax, %r10
    adcq %rdx, %r11
    movq %rcx, 48(%rdi)
    movq 104(%rsi), %rax
    mulq %r9
    addq %rax, %r13
    adcq %rdx, %r14
    movq %r12, 104(%rdi)
    xorl %r12d, %r12d
    movq 112(%rsi), %rax
    mulq %r8
    addq %rax, %r13
    adcq %rdx, %r14
    adcq $0, %r12
    movq 112(%rsi), %rax
    mulq %r9
    addq %rax, %r14
    adcq %rdx, %r12
    movq %r13, 112(%rdi)
    movq 128(%rdi), %r8
    movq %r14, 120(%rdi)
    movq %r12, 128(%rdi)
    addq %r10, 56(%rdi)
    adcq %r11, 64(%rdi)
    jnc .Lmul_two_fixed_15_done
    leaq 72(%rdi), %rax
    leaq 136(%rdi), %rdx
.Lmul_two_fixed_15_carry:
    addq $1, (%rax)
    jnc .Lmul_two_fixed_15_done
    addq $8, %rax
    cmpq %rdx, %rax
    jb .Lmul_two_fixed_15_carry
.Lmul_two_fixed_15_done:
    cmpq $1, 128(%rdi)
    movl $17, %eax
    sbbq $0, %rax
    movq %rax, (%r8)
    movl $1, %eax
    popq %r14
    .cfi_restore %r14
    .cfi_adjust_cfa_offset -8
    popq %r13
    .cfi_restore %r13
    .cfi_adjust_cfa_offset -8
    popq %r12
    .cfi_restore %r12
    .cfi_adjust_cfa_offset -8
    ret
/* Two fixed half-windows retain independent carries without loop/count state. */
.p2align 4
.Lmul_two_fixed_16:
    endbr64
    pushq %r12
    .cfi_adjust_cfa_offset 8
    .cfi_offset %r12, -16
    pushq %r13
    .cfi_adjust_cfa_offset 8
    .cfi_offset %r13, -24
    pushq %r14
    .cfi_adjust_cfa_offset 8
    .cfi_offset %r14, -32
    movq %r8, 136(%rdi)
    movq %rax, %r8
    movq 0(%rsi), %rax
    mulq %r8
    movq %rax, %rcx
    movq %rdx, %r10
    movq 0(%rsi), %rax
    mulq %r9
    addq %rax, %r10
    adcq $0, %rdx
    movq %rdx, %r11
    movq %rcx, 0(%rdi)
    movq 64(%rsi), %rax
    mulq %r8
    movq %rax, %r12
    movq %rdx, %r13
    movq 64(%rsi), %rax
    mulq %r9
    addq %rax, %r13
    adcq $0, %rdx
    movq %rdx, %r14
    movq %r12, 64(%rdi)
    xorl %ecx, %ecx
    movq 8(%rsi), %rax
    mulq %r8
    addq %rax, %r10
    adcq %rdx, %r11
    adcq $0, %rcx
    xorl %r12d, %r12d
    movq 72(%rsi), %rax
    mulq %r8
    addq %rax, %r13
    adcq %rdx, %r14
    adcq $0, %r12
    movq 8(%rsi), %rax
    mulq %r9
    addq %rax, %r11
    adcq %rdx, %rcx
    movq %r10, 8(%rdi)
    movq 72(%rsi), %rax
    mulq %r9
    addq %rax, %r14
    adcq %rdx, %r12
    movq %r13, 72(%rdi)
    xorl %r10d, %r10d
    movq 16(%rsi), %rax
    mulq %r8
    addq %rax, %r11
    adcq %rdx, %rcx
    adcq $0, %r10
    xorl %r13d, %r13d
    movq 80(%rsi), %rax
    mulq %r8
    addq %rax, %r14
    adcq %rdx, %r12
    adcq $0, %r13
    movq 16(%rsi), %rax
    mulq %r9
    addq %rax, %rcx
    adcq %rdx, %r10
    movq %r11, 16(%rdi)
    movq 80(%rsi), %rax
    mulq %r9
    addq %rax, %r12
    adcq %rdx, %r13
    movq %r14, 80(%rdi)
    xorl %r11d, %r11d
    movq 24(%rsi), %rax
    mulq %r8
    addq %rax, %rcx
    adcq %rdx, %r10
    adcq $0, %r11
    xorl %r14d, %r14d
    movq 88(%rsi), %rax
    mulq %r8
    addq %rax, %r12
    adcq %rdx, %r13
    adcq $0, %r14
    movq 24(%rsi), %rax
    mulq %r9
    addq %rax, %r10
    adcq %rdx, %r11
    movq %rcx, 24(%rdi)
    movq 88(%rsi), %rax
    mulq %r9
    addq %rax, %r13
    adcq %rdx, %r14
    movq %r12, 88(%rdi)
    xorl %ecx, %ecx
    movq 32(%rsi), %rax
    mulq %r8
    addq %rax, %r10
    adcq %rdx, %r11
    adcq $0, %rcx
    xorl %r12d, %r12d
    movq 96(%rsi), %rax
    mulq %r8
    addq %rax, %r13
    adcq %rdx, %r14
    adcq $0, %r12
    movq 32(%rsi), %rax
    mulq %r9
    addq %rax, %r11
    adcq %rdx, %rcx
    movq %r10, 32(%rdi)
    movq 96(%rsi), %rax
    mulq %r9
    addq %rax, %r14
    adcq %rdx, %r12
    movq %r13, 96(%rdi)
    xorl %r10d, %r10d
    movq 40(%rsi), %rax
    mulq %r8
    addq %rax, %r11
    adcq %rdx, %rcx
    adcq $0, %r10
    xorl %r13d, %r13d
    movq 104(%rsi), %rax
    mulq %r8
    addq %rax, %r14
    adcq %rdx, %r12
    adcq $0, %r13
    movq 40(%rsi), %rax
    mulq %r9
    addq %rax, %rcx
    adcq %rdx, %r10
    movq %r11, 40(%rdi)
    movq 104(%rsi), %rax
    mulq %r9
    addq %rax, %r12
    adcq %rdx, %r13
    movq %r14, 104(%rdi)
    xorl %r11d, %r11d
    movq 48(%rsi), %rax
    mulq %r8
    addq %rax, %rcx
    adcq %rdx, %r10
    adcq $0, %r11
    xorl %r14d, %r14d
    movq 112(%rsi), %rax
    mulq %r8
    addq %rax, %r12
    adcq %rdx, %r13
    adcq $0, %r14
    movq 48(%rsi), %rax
    mulq %r9
    addq %rax, %r10
    adcq %rdx, %r11
    movq %rcx, 48(%rdi)
    movq 112(%rsi), %rax
    mulq %r9
    addq %rax, %r13
    adcq %rdx, %r14
    movq %r12, 112(%rdi)
    xorl %ecx, %ecx
    movq 56(%rsi), %rax
    mulq %r8
    addq %rax, %r10
    adcq %rdx, %r11
    adcq $0, %rcx
    xorl %r12d, %r12d
    movq 120(%rsi), %rax
    mulq %r8
    addq %rax, %r13
    adcq %rdx, %r14
    adcq $0, %r12
    movq 56(%rsi), %rax
    mulq %r9
    addq %rax, %r11
    adcq %rdx, %rcx
    movq %r10, 56(%rdi)
    movq 120(%rsi), %rax
    mulq %r9
    addq %rax, %r14
    adcq %rdx, %r12
    movq %r13, 120(%rdi)
    movq 136(%rdi), %r8
    movq %r14, 128(%rdi)
    movq %r12, 136(%rdi)
    addq %r11, 64(%rdi)
    adcq %rcx, 72(%rdi)
    jnc .Lmul_two_fixed_16_done
    leaq 80(%rdi), %rax
    leaq 144(%rdi), %rdx
.Lmul_two_fixed_16_carry:
    addq $1, (%rax)
    jnc .Lmul_two_fixed_16_done
    addq $8, %rax
    cmpq %rdx, %rax
    jb .Lmul_two_fixed_16_carry
.Lmul_two_fixed_16_done:
    cmpq $1, 136(%rdi)
    movl $18, %eax
    sbbq $0, %rax
    movq %rax, (%r8)
    movl $1, %eax
    popq %r14
    .cfi_restore %r14
    .cfi_adjust_cfa_offset -8
    popq %r13
    .cfi_restore %r13
    .cfi_adjust_cfa_offset -8
    popq %r12
    .cfi_restore %r12
    .cfi_adjust_cfa_offset -8
    ret
/* Two fixed half-windows retain independent carries without loop/count state. */
.p2align 4
.Lmul_two_fixed_17:
    endbr64
    pushq %r12
    .cfi_adjust_cfa_offset 8
    .cfi_offset %r12, -16
    pushq %r13
    .cfi_adjust_cfa_offset 8
    .cfi_offset %r13, -24
    pushq %r14
    .cfi_adjust_cfa_offset 8
    .cfi_offset %r14, -32
    movq %r8, 144(%rdi)
    movq %rax, %r8
    movq 0(%rsi), %rax
    mulq %r8
    movq %rax, %rcx
    movq %rdx, %r10
    movq 0(%rsi), %rax
    mulq %r9
    addq %rax, %r10
    adcq $0, %rdx
    movq %rdx, %r11
    movq %rcx, 0(%rdi)
    movq 64(%rsi), %rax
    mulq %r8
    movq %rax, %r12
    movq %rdx, %r13
    movq 64(%rsi), %rax
    mulq %r9
    addq %rax, %r13
    adcq $0, %rdx
    movq %rdx, %r14
    movq %r12, 64(%rdi)
    xorl %ecx, %ecx
    movq 8(%rsi), %rax
    mulq %r8
    addq %rax, %r10
    adcq %rdx, %r11
    adcq $0, %rcx
    xorl %r12d, %r12d
    movq 72(%rsi), %rax
    mulq %r8
    addq %rax, %r13
    adcq %rdx, %r14
    adcq $0, %r12
    movq 8(%rsi), %rax
    mulq %r9
    addq %rax, %r11
    adcq %rdx, %rcx
    movq %r10, 8(%rdi)
    movq 72(%rsi), %rax
    mulq %r9
    addq %rax, %r14
    adcq %rdx, %r12
    movq %r13, 72(%rdi)
    xorl %r10d, %r10d
    movq 16(%rsi), %rax
    mulq %r8
    addq %rax, %r11
    adcq %rdx, %rcx
    adcq $0, %r10
    xorl %r13d, %r13d
    movq 80(%rsi), %rax
    mulq %r8
    addq %rax, %r14
    adcq %rdx, %r12
    adcq $0, %r13
    movq 16(%rsi), %rax
    mulq %r9
    addq %rax, %rcx
    adcq %rdx, %r10
    movq %r11, 16(%rdi)
    movq 80(%rsi), %rax
    mulq %r9
    addq %rax, %r12
    adcq %rdx, %r13
    movq %r14, 80(%rdi)
    xorl %r11d, %r11d
    movq 24(%rsi), %rax
    mulq %r8
    addq %rax, %rcx
    adcq %rdx, %r10
    adcq $0, %r11
    xorl %r14d, %r14d
    movq 88(%rsi), %rax
    mulq %r8
    addq %rax, %r12
    adcq %rdx, %r13
    adcq $0, %r14
    movq 24(%rsi), %rax
    mulq %r9
    addq %rax, %r10
    adcq %rdx, %r11
    movq %rcx, 24(%rdi)
    movq 88(%rsi), %rax
    mulq %r9
    addq %rax, %r13
    adcq %rdx, %r14
    movq %r12, 88(%rdi)
    xorl %ecx, %ecx
    movq 32(%rsi), %rax
    mulq %r8
    addq %rax, %r10
    adcq %rdx, %r11
    adcq $0, %rcx
    xorl %r12d, %r12d
    movq 96(%rsi), %rax
    mulq %r8
    addq %rax, %r13
    adcq %rdx, %r14
    adcq $0, %r12
    movq 32(%rsi), %rax
    mulq %r9
    addq %rax, %r11
    adcq %rdx, %rcx
    movq %r10, 32(%rdi)
    movq 96(%rsi), %rax
    mulq %r9
    addq %rax, %r14
    adcq %rdx, %r12
    movq %r13, 96(%rdi)
    xorl %r10d, %r10d
    movq 40(%rsi), %rax
    mulq %r8
    addq %rax, %r11
    adcq %rdx, %rcx
    adcq $0, %r10
    xorl %r13d, %r13d
    movq 104(%rsi), %rax
    mulq %r8
    addq %rax, %r14
    adcq %rdx, %r12
    adcq $0, %r13
    movq 40(%rsi), %rax
    mulq %r9
    addq %rax, %rcx
    adcq %rdx, %r10
    movq %r11, 40(%rdi)
    movq 104(%rsi), %rax
    mulq %r9
    addq %rax, %r12
    adcq %rdx, %r13
    movq %r14, 104(%rdi)
    xorl %r11d, %r11d
    movq 48(%rsi), %rax
    mulq %r8
    addq %rax, %rcx
    adcq %rdx, %r10
    adcq $0, %r11
    xorl %r14d, %r14d
    movq 112(%rsi), %rax
    mulq %r8
    addq %rax, %r12
    adcq %rdx, %r13
    adcq $0, %r14
    movq 48(%rsi), %rax
    mulq %r9
    addq %rax, %r10
    adcq %rdx, %r11
    movq %rcx, 48(%rdi)
    movq 112(%rsi), %rax
    mulq %r9
    addq %rax, %r13
    adcq %rdx, %r14
    movq %r12, 112(%rdi)
    xorl %ecx, %ecx
    movq 56(%rsi), %rax
    mulq %r8
    addq %rax, %r10
    adcq %rdx, %r11
    adcq $0, %rcx
    xorl %r12d, %r12d
    movq 120(%rsi), %rax
    mulq %r8
    addq %rax, %r13
    adcq %rdx, %r14
    adcq $0, %r12
    movq 56(%rsi), %rax
    mulq %r9
    addq %rax, %r11
    adcq %rdx, %rcx
    movq %r10, 56(%rdi)
    movq 120(%rsi), %rax
    mulq %r9
    addq %rax, %r14
    adcq %rdx, %r12
    movq %r13, 120(%rdi)
    xorl %r13d, %r13d
    movq 128(%rsi), %rax
    mulq %r8
    addq %rax, %r14
    adcq %rdx, %r12
    adcq $0, %r13
    movq 128(%rsi), %rax
    mulq %r9
    addq %rax, %r12
    adcq %rdx, %r13
    movq %r14, 128(%rdi)
    movq 144(%rdi), %r8
    movq %r12, 136(%rdi)
    movq %r13, 144(%rdi)
    addq %r11, 64(%rdi)
    adcq %rcx, 72(%rdi)
    jnc .Lmul_two_fixed_17_done
    leaq 80(%rdi), %rax
    leaq 152(%rdi), %rdx
.Lmul_two_fixed_17_carry:
    addq $1, (%rax)
    jnc .Lmul_two_fixed_17_done
    addq $8, %rax
    cmpq %rdx, %rax
    jb .Lmul_two_fixed_17_carry
.Lmul_two_fixed_17_done:
    cmpq $1, 144(%rdi)
    movl $19, %eax
    sbbq $0, %rax
    movq %rax, (%r8)
    movl $1, %eax
    popq %r14
    .cfi_restore %r14
    .cfi_adjust_cfa_offset -8
    popq %r13
    .cfi_restore %r13
    .cfi_adjust_cfa_offset -8
    popq %r12
    .cfi_restore %r12
    .cfi_adjust_cfa_offset -8
    ret

    .cfi_endproc
.size numz_words_mul_two, .-numz_words_mul_two

.pushsection .rodata
.p2align 2
.Lmul_two_medium_table:
    .long .Lmul_two_fixed_13-.Lmul_two_medium_table
    .long .Lmul_two_fixed_14-.Lmul_two_medium_table
    .long .Lmul_two_fixed_15-.Lmul_two_medium_table
    .long .Lmul_two_fixed_16-.Lmul_two_medium_table
    .long .Lmul_two_fixed_17-.Lmul_two_medium_table
.popsection

/* Three-limb convolution uses R10:R11:RBX as the accumulator. R12/R13
 * retain two preceding source words, permitting exact aliases; R14 holds
 * the current source word. R8/R9/RBP cache the three multiplier words.
 * The 65/66-bit column carry is shifted between columns, never truncated.
 * SysV: output RDI, left RSI, count RDX (at least three), right RCX. */
.p2align 4
.globl numz_words_mul_three
.type numz_words_mul_three, @function
numz_words_mul_three:
    .cfi_startproc
    endbr64
    testq %rdx, %rdx
    jz .Lmul_three_empty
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
    movq (%rcx), %r8
    movq 8(%rcx), %r9
    movq 16(%rcx), %rbp
    movq %rdx, %rcx
    subq $2, %rcx
    movq (%rsi), %r13
    movq 8(%rsi), %r14
    movq %r13, %rax
    mulq %r8
    movq %rax, (%rdi)
    movq %rdx, %r10
    xorl %r11d, %r11d
    xorl %ebx, %ebx
    movq %r14, %rax
    mulq %r8
    addq %rax, %r10
    adcq %rdx, %r11
    adcq $0, %rbx
    movq %r13, %rax
    mulq %r9
    addq %rax, %r10
    adcq %rdx, %r11
    adcq $0, %rbx
    movq %r10, 8(%rdi)
    movq %r11, %r10
    movq %rbx, %r11
    movq %r13, %r12
    movq %r14, %r13
    addq $16, %rsi
    addq $16, %rdi
.p2align 4
.Lmul_three_loop:
    movq (%rsi), %r14
    xorl %ebx, %ebx
    movq %r14, %rax
    mulq %r8
    addq %rax, %r10
    adcq %rdx, %r11
    adcq $0, %rbx
    movq %r13, %rax
    mulq %r9
    addq %rax, %r10
    adcq %rdx, %r11
    adcq $0, %rbx
    movq %r12, %rax
    mulq %rbp
    addq %rax, %r10
    adcq %rdx, %r11
    adcq $0, %rbx
    movq %r10, (%rdi)
    movq %r11, %r10
    movq %rbx, %r11
    movq %r13, %r12
    movq %r14, %r13
    addq $8, %rsi
    addq $8, %rdi
    decq %rcx
    jnz .Lmul_three_loop
    xorl %ebx, %ebx
    movq %r13, %rax
    mulq %r9
    addq %rax, %r10
    adcq %rdx, %r11
    adcq $0, %rbx
    movq %r12, %rax
    mulq %rbp
    addq %rax, %r10
    adcq %rdx, %r11
    adcq $0, %rbx
    movq %r10, (%rdi)
    movq %r11, %r10
    movq %rbx, %r11
    movq %r13, %rax
    mulq %rbp
    addq %rax, %r10
    adcq %rdx, %r11
    movq %r10, 8(%rdi)
    movq %r11, 16(%rdi)
    movq %r11, %rax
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
.Lmul_three_empty:
    xorl %eax, %eax
    ret
    .cfi_endproc
.size numz_words_mul_three, .-numz_words_mul_three

/* Pair adjacent products before carrying into the high word. Each pair needs
 * three carry additions rather than four, without optional ISA or saved registers.
 * SysV: output RDI, input RSI, count RDX, multiplier RCX. Exact aliases are valid. */
.p2align 4
.globl numz_words_mul_word
.type numz_words_mul_word, @function
numz_words_mul_word:
    .cfi_startproc
    endbr64
    testq %rdx, %rdx
    jz .Lmul_word_empty
    movq %rdx, %r10
    movq %rcx, %r8
    xorl %r9d, %r9d
    cmpq $8, %r10
    jb .Lmul_word_tail_four
.p2align 4
.Lmul_word_eight:
    movq 0(%rsi), %rax
    mulq %r8
    movq %rax, %rcx
    movq %rdx, %r11
    movq 8(%rsi), %rax
    mulq %r8
    addq %r9, %rcx
    adcq %r11, %rax
    adcq $0, %rdx
    movq %rcx, 0(%rdi)
    movq %rax, 8(%rdi)
    movq %rdx, %r9
    movq 16(%rsi), %rax
    mulq %r8
    movq %rax, %rcx
    movq %rdx, %r11
    movq 24(%rsi), %rax
    mulq %r8
    addq %r9, %rcx
    adcq %r11, %rax
    adcq $0, %rdx
    movq %rcx, 16(%rdi)
    movq %rax, 24(%rdi)
    movq %rdx, %r9
    movq 32(%rsi), %rax
    mulq %r8
    movq %rax, %rcx
    movq %rdx, %r11
    movq 40(%rsi), %rax
    mulq %r8
    addq %r9, %rcx
    adcq %r11, %rax
    adcq $0, %rdx
    movq %rcx, 32(%rdi)
    movq %rax, 40(%rdi)
    movq %rdx, %r9
    movq 48(%rsi), %rax
    mulq %r8
    movq %rax, %rcx
    movq %rdx, %r11
    movq 56(%rsi), %rax
    mulq %r8
    addq %r9, %rcx
    adcq %r11, %rax
    adcq $0, %rdx
    movq %rcx, 48(%rdi)
    movq %rax, 56(%rdi)
    movq %rdx, %r9
    leaq 64(%rsi), %rsi
    leaq 64(%rdi), %rdi
    subq $8, %r10
    cmpq $8, %r10
    jae .Lmul_word_eight
    testq %r10, %r10
    jz .Lmul_word_done
.Lmul_word_tail_four:
    cmpq $4, %r10
    jb .Lmul_word_tail_two
.p2align 4
.Lmul_word_four:
    movq 0(%rsi), %rax
    mulq %r8
    movq %rax, %rcx
    movq %rdx, %r11
    movq 8(%rsi), %rax
    mulq %r8
    addq %r9, %rcx
    adcq %r11, %rax
    adcq $0, %rdx
    movq %rcx, 0(%rdi)
    movq %rax, 8(%rdi)
    movq %rdx, %r9
    movq 16(%rsi), %rax
    mulq %r8
    movq %rax, %rcx
    movq %rdx, %r11
    movq 24(%rsi), %rax
    mulq %r8
    addq %r9, %rcx
    adcq %r11, %rax
    adcq $0, %rdx
    movq %rcx, 16(%rdi)
    movq %rax, 24(%rdi)
    movq %rdx, %r9
    leaq 32(%rsi), %rsi
    leaq 32(%rdi), %rdi
    subq $4, %r10
.Lmul_word_tail_two:
    cmpq $2, %r10
    jb .Lmul_word_tail_one
    ja .Lmul_word_three_tail
    movq 0(%rsi), %rax
    mulq %r8
    movq %rax, %rcx
    movq %rdx, %r11
    movq 8(%rsi), %rax
    mulq %r8
    addq %r9, %rcx
    adcq %r11, %rax
    adcq $0, %rdx
    movq %rcx, 0(%rdi)
    movq %rax, 8(%rdi)
    movq %rdx, 16(%rdi)
    movq %rdx, %rax
    ret
.Lmul_word_tail_one:
    testq %r10, %r10
    jz .Lmul_word_done
    movq (%rsi), %rax
    mulq %r8
    addq %r9, %rax
    adcq $0, %rdx
    movq %rax, (%rdi)
    movq %rdx, %r9
    addq $8, %rdi
.Lmul_word_done:
    movq %r9, (%rdi)
    movq %r9, %rax
    ret
.Lmul_word_empty:
    xorl %eax, %eax
    ret
    .cfi_endproc
.size numz_words_mul_word, .-numz_words_mul_word

/* A three-word remainder shares one carry chain, including an incoming carry
 * from preceding packets. Capture all products before stores for exact aliases.
 * R8 retains the multiplier and R9 the incoming high word. */
.p2align 4
.type .Lmul_word_three_tail, @function
.Lmul_word_three_tail:
    .cfi_startproc
    movq (%rsi), %rax
    mulq %r8
    movq %rax, %rcx
    movq %rdx, %r11
    movq 8(%rsi), %rax
    mulq %r8
    addq %r9, %rcx
    adcq %r11, %rax
    adcq $0, %rdx
    movq %rax, %r10
    movq %rdx, %r9
    movq 16(%rsi), %rax
    mulq %r8
    addq %r9, %rax
    adcq $0, %rdx
    movq %rcx, (%rdi)
    movq %r10, 8(%rdi)
    movq %rax, 16(%rdi)
    movq %rdx, 24(%rdi)
    movq %rdx, %rax
    ret
    .cfi_endproc
.size .Lmul_word_three_tail, .-.Lmul_word_three_tail

/* A fixed two-word product fits caller-saved registers. Cache all input words,
 * retain the 65-bit cross-product carry, then form the highest two words.
 * SysV: output RDI, left RSI, right RDX. Every exact alias is permitted. */
.p2align 4
.globl numz_words_mul_pair
.type numz_words_mul_pair, @function
numz_words_mul_pair:
    .cfi_startproc
    endbr64
    movq 0(%rdx), %r10
    movq 8(%rdx), %r11
    movq 0(%rsi), %r8
    movq 8(%rsi), %r9
    movq %r8, %rax
    mulq %r10
    movq %rax, 0(%rdi)
    movq %rdx, %rcx
    movq %r8, %rax
    mulq %r11
    addq %rax, %rcx
    adcq $0, %rdx
    movq %rdx, %rsi
    xorl %r8d, %r8d
    movq %r9, %rax
    mulq %r10
    addq %rax, %rcx
    adcq %rdx, %rsi
    adcq $0, %r8
    movq %rcx, 8(%rdi)
    movq %r9, %rax
    mulq %r11
    addq %rsi, %rax
    adcq %r8, %rdx
    movq %rax, 16(%rdi)
    movq %rdx, 24(%rdi)
    movq %rdx, %rax
    ret
    .cfi_endproc
.size numz_words_mul_pair, .-numz_words_mul_pair

/* Fixed four-word convolution captures every input before its first store.
 * RCX, R13 and R14 rotate through the three-word accumulator roles. The five saved registers
 * replace all temporary allocation, input copies and loop control for this size.
 * SysV: output RDI, left RSI, right RDX. Exact aliases, including all equal, are valid. */
.p2align 4
.globl numz_words_mul_four
.type numz_words_mul_four, @function
numz_words_mul_four:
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
    movq 0(%rdx), %rbx
    movq 8(%rdx), %rbp
    movq 16(%rdx), %r12
    movq 0(%rsi), %r8
    movq 8(%rsi), %r9
    movq 16(%rsi), %r10
    movq 24(%rsi), %r11
    movq 24(%rdx), %rsi
    /* Seed the first product and rotate accumulator roles between later columns. */
    movq %r8, %rax
    mulq %rbx
    movq %rax, 0(%rdi)
    movq %rdx, %rcx
    xorl %r13d, %r13d
    /* Product column 1. */
    xorl %r14d, %r14d
    movq %r8, %rax
    mulq %rbp
    addq %rax, %rcx
    adcq %rdx, %r13
    movq %r9, %rax
    mulq %rbx
    addq %rax, %rcx
    adcq %rdx, %r13
    adcq $0, %r14
    movq %rcx, 8(%rdi)
    /* Product column 2. */
    xorl %ecx, %ecx
    movq %r8, %rax
    mulq %r12
    addq %rax, %r13
    adcq %rdx, %r14
    adcq $0, %rcx
    movq %r9, %rax
    mulq %rbp
    addq %rax, %r13
    adcq %rdx, %r14
    adcq $0, %rcx
    movq %r10, %rax
    mulq %rbx
    addq %rax, %r13
    adcq %rdx, %r14
    adcq $0, %rcx
    movq %r13, 16(%rdi)
    /* Product column 3. */
    xorl %r13d, %r13d
    movq %r8, %rax
    mulq %rsi
    addq %rax, %r14
    adcq %rdx, %rcx
    adcq $0, %r13
    movq %r9, %rax
    mulq %r12
    addq %rax, %r14
    adcq %rdx, %rcx
    adcq $0, %r13
    movq %r10, %rax
    mulq %rbp
    addq %rax, %r14
    adcq %rdx, %rcx
    adcq $0, %r13
    movq %r11, %rax
    mulq %rbx
    addq %rax, %r14
    adcq %rdx, %rcx
    adcq $0, %r13
    movq %r14, 24(%rdi)
    /* Product column 4. */
    xorl %r14d, %r14d
    movq %r9, %rax
    mulq %rsi
    addq %rax, %rcx
    adcq %rdx, %r13
    adcq $0, %r14
    movq %r10, %rax
    mulq %r12
    addq %rax, %rcx
    adcq %rdx, %r13
    adcq $0, %r14
    movq %r11, %rax
    mulq %rbp
    addq %rax, %rcx
    adcq %rdx, %r13
    adcq $0, %r14
    movq %rcx, 32(%rdi)
    /* Product column 5. */
    xorl %ecx, %ecx
    movq %r10, %rax
    mulq %rsi
    addq %rax, %r13
    adcq %rdx, %r14
    adcq $0, %rcx
    movq %r11, %rax
    mulq %r12
    addq %rax, %r13
    adcq %rdx, %r14
    adcq $0, %rcx
    movq %r13, 40(%rdi)
    /* The final column has no carry beyond the eight-word product. */
    movq %r11, %rax
    mulq %rsi
    addq %rax, %r14
    adcq %rdx, %rcx
    movq %r14, 48(%rdi)
    movq %rcx, 56(%rdi)
    movq %rcx, %rax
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
.size numz_words_mul_four, .-numz_words_mul_four

/* Add count words and return the final carry/borrow as zero or one.
 * System V arguments: output = rdi, left = rsi, right = rdx, count = rcx.
 * r8 starts with the four-word block count; rcx holds the remainder. CLC preserves SHR's zero
 * flag, and DEC, LEA, MOV and branches preserve the live carry flag.
 * A pre-decremented tail count becomes negative when exhausted, allowing
 * ordinary sign branches without clearing the live carry flag.
 * Biasing r8 by one lets the eight-word loop consume pairs using only DEC and
 * branches. An even count exits straight to the tail; an odd count finishes
 * with one four-word group. The largest possible block count fits signed r8.
 */
.p2align 4
.globl numz_words_add
.type numz_words_add, @function
numz_words_add:
    .cfi_startproc
    endbr64
    movq %rcx, %r8
    cmpq $32, %rcx
    jae .Ladd_wide
    andl $3, %ecx
    shrq $2, %r8
    clc
.Ladd_resume:
    jz .Ladd_tail
    decq %r8
    jz .Ladd_blocks
.p2align 4
.Ladd_eight:
    movq 0(%rsi), %rax
    adcq 0(%rdx), %rax
    movq %rax, 0(%rdi)
    movq 8(%rsi), %rax
    adcq 8(%rdx), %rax
    movq %rax, 8(%rdi)
    movq 16(%rsi), %rax
    adcq 16(%rdx), %rax
    movq %rax, 16(%rdi)
    movq 24(%rsi), %rax
    adcq 24(%rdx), %rax
    movq %rax, 24(%rdi)
    movq 32(%rsi), %rax
    adcq 32(%rdx), %rax
    movq %rax, 32(%rdi)
    movq 40(%rsi), %rax
    adcq 40(%rdx), %rax
    movq %rax, 40(%rdi)
    movq 48(%rsi), %rax
    adcq 48(%rdx), %rax
    movq %rax, 48(%rdi)
    movq 56(%rsi), %rax
    adcq 56(%rdx), %rax
    movq %rax, 56(%rdi)
    leaq 64(%rsi), %rsi
    leaq 64(%rdx), %rdx
    leaq 64(%rdi), %rdi
    decq %r8
    jz .Ladd_tail
    decq %r8
    jnz .Ladd_eight
.Ladd_blocks:
    movq 0(%rsi), %rax
    adcq 0(%rdx), %rax
    movq %rax, 0(%rdi)
    movq 8(%rsi), %rax
    adcq 8(%rdx), %rax
    movq %rax, 8(%rdi)
    movq 16(%rsi), %rax
    adcq 16(%rdx), %rax
    movq %rax, 16(%rdi)
    movq 24(%rsi), %rax
    adcq 24(%rdx), %rax
    movq %rax, 24(%rdi)
    leaq 32(%rsi), %rsi
    leaq 32(%rdx), %rdx
    leaq 32(%rdi), %rdi
.Ladd_tail:
    decl %ecx
    js .Ladd_done
    movq 0(%rsi), %rax
    adcq 0(%rdx), %rax
    movq %rax, 0(%rdi)
    decl %ecx
    js .Ladd_done
    movq 8(%rsi), %rax
    adcq 8(%rdx), %rax
    movq %rax, 8(%rdi)
    decl %ecx
    js .Ladd_done
    movq 16(%rsi), %rax
    adcq 16(%rdx), %rax
    movq %rax, 16(%rdi)
.Ladd_done:
    setc %al
    movzbl %al, %eax
    ret
/* Sixteen-word groups halve pointer/count maintenance on long sums. The final
 * carry is saved only once before remainder setup; BT restores CF and preserves
 * SHR's ZF so the existing bounded eight/four/one-word tails are shared unchanged. */
.Ladd_wide:
    andl $15, %ecx
    shrq $4, %r8
    clc
.p2align 4
.Ladd_sixteen:
    movq 0(%rsi), %rax
    adcq 0(%rdx), %rax
    movq %rax, 0(%rdi)
    movq 8(%rsi), %rax
    adcq 8(%rdx), %rax
    movq %rax, 8(%rdi)
    movq 16(%rsi), %rax
    adcq 16(%rdx), %rax
    movq %rax, 16(%rdi)
    movq 24(%rsi), %rax
    adcq 24(%rdx), %rax
    movq %rax, 24(%rdi)
    movq 32(%rsi), %rax
    adcq 32(%rdx), %rax
    movq %rax, 32(%rdi)
    movq 40(%rsi), %rax
    adcq 40(%rdx), %rax
    movq %rax, 40(%rdi)
    movq 48(%rsi), %rax
    adcq 48(%rdx), %rax
    movq %rax, 48(%rdi)
    movq 56(%rsi), %rax
    adcq 56(%rdx), %rax
    movq %rax, 56(%rdi)
    movq 64(%rsi), %rax
    adcq 64(%rdx), %rax
    movq %rax, 64(%rdi)
    movq 72(%rsi), %rax
    adcq 72(%rdx), %rax
    movq %rax, 72(%rdi)
    movq 80(%rsi), %rax
    adcq 80(%rdx), %rax
    movq %rax, 80(%rdi)
    movq 88(%rsi), %rax
    adcq 88(%rdx), %rax
    movq %rax, 88(%rdi)
    movq 96(%rsi), %rax
    adcq 96(%rdx), %rax
    movq %rax, 96(%rdi)
    movq 104(%rsi), %rax
    adcq 104(%rdx), %rax
    movq %rax, 104(%rdi)
    movq 112(%rsi), %rax
    adcq 112(%rdx), %rax
    movq %rax, 112(%rdi)
    movq 120(%rsi), %rax
    adcq 120(%rdx), %rax
    movq %rax, 120(%rdi)
    leaq 128(%rsi), %rsi
    leaq 128(%rdx), %rdx
    leaq 128(%rdi), %rdi
    decq %r8
    jnz .Ladd_sixteen
    setc %r11b
    movq %rcx, %r8
    andl $3, %ecx
    shrq $2, %r8
    btl $0, %r11d
    jmp .Ladd_resume
    .cfi_endproc
.size numz_words_add, .-numz_words_add

/* Subtract count words and return the final carry/borrow as zero or one.
 * System V arguments: output = rdi, left = rsi, right = rdx, count = rcx.
 * r8 starts with the four-word block count; rcx holds the remainder. CLC preserves SHR's zero
 * flag, and DEC, LEA, MOV and branches preserve the live carry flag.
 * A pre-decremented tail count becomes negative when exhausted, allowing
 * ordinary sign branches without clearing the live carry flag.
 * Biasing r8 by one lets the eight-word loop consume pairs using only DEC and
 * branches. An even count exits straight to the tail; an odd count finishes
 * with one four-word group. The largest possible block count fits signed r8.
 */
.p2align 4
.globl numz_words_sub
.type numz_words_sub, @function
numz_words_sub:
    .cfi_startproc
    endbr64
    movq %rcx, %r8
    andl $3, %ecx
    shrq $2, %r8
    clc
    jz .Lsub_tail
    decq %r8
    jz .Lsub_blocks
.p2align 4
.Lsub_eight:
    movq 0(%rsi), %rax
    sbbq 0(%rdx), %rax
    movq %rax, 0(%rdi)
    movq 8(%rsi), %rax
    sbbq 8(%rdx), %rax
    movq %rax, 8(%rdi)
    movq 16(%rsi), %rax
    sbbq 16(%rdx), %rax
    movq %rax, 16(%rdi)
    movq 24(%rsi), %rax
    sbbq 24(%rdx), %rax
    movq %rax, 24(%rdi)
    movq 32(%rsi), %rax
    sbbq 32(%rdx), %rax
    movq %rax, 32(%rdi)
    movq 40(%rsi), %rax
    sbbq 40(%rdx), %rax
    movq %rax, 40(%rdi)
    movq 48(%rsi), %rax
    sbbq 48(%rdx), %rax
    movq %rax, 48(%rdi)
    movq 56(%rsi), %rax
    sbbq 56(%rdx), %rax
    movq %rax, 56(%rdi)
    leaq 64(%rsi), %rsi
    leaq 64(%rdx), %rdx
    leaq 64(%rdi), %rdi
    decq %r8
    jz .Lsub_tail
    decq %r8
    jnz .Lsub_eight
.Lsub_blocks:
    movq 0(%rsi), %rax
    sbbq 0(%rdx), %rax
    movq %rax, 0(%rdi)
    movq 8(%rsi), %rax
    sbbq 8(%rdx), %rax
    movq %rax, 8(%rdi)
    movq 16(%rsi), %rax
    sbbq 16(%rdx), %rax
    movq %rax, 16(%rdi)
    movq 24(%rsi), %rax
    sbbq 24(%rdx), %rax
    movq %rax, 24(%rdi)
    leaq 32(%rsi), %rsi
    leaq 32(%rdx), %rdx
    leaq 32(%rdi), %rdi
.Lsub_tail:
    decl %ecx
    js .Lsub_done
    movq 0(%rsi), %rax
    sbbq 0(%rdx), %rax
    movq %rax, 0(%rdi)
    decl %ecx
    js .Lsub_done
    movq 8(%rsi), %rax
    sbbq 8(%rdx), %rax
    movq %rax, 8(%rdi)
    decl %ecx
    js .Lsub_done
    movq 16(%rsi), %rax
    sbbq 16(%rdx), %rax
    movq %rax, 16(%rdi)
.Lsub_done:
    setc %al
    movzbl %al, %eax
    ret
    .cfi_endproc
.size numz_words_sub, .-numz_words_sub

/* Direct destination arithmetic shares one borrow chain without reloading a separate left span. */
.p2align 4
.globl numz_words_sub_inplace
.hidden numz_words_sub_inplace
.type numz_words_sub_inplace, @function
numz_words_sub_inplace:
    .cfi_startproc
    endbr64
    cmpq $4, %rdx
    je .Lsub_inplace_fixed
    cmpq $8, %rdx
    je .Lsub_inplace_fixed
    movq %rdx, %r8
    andl $3, %edx
    shrq $2, %r8
    clc
    jz .Lsub_inplace_tail
.Lsub_inplace_packet:
    movq (%rsi), %rax
    sbbq %rax, (%rdi)
    movq 8(%rsi), %rax
    sbbq %rax, 8(%rdi)
    movq 16(%rsi), %rax
    sbbq %rax, 16(%rdi)
    movq 24(%rsi), %rax
    sbbq %rax, 24(%rdi)
    leaq 32(%rsi), %rsi
    leaq 32(%rdi), %rdi
    decq %r8
    jnz .Lsub_inplace_packet
.Lsub_inplace_tail:
    decl %edx
    js .Lsub_inplace_done
    movq (%rsi), %rax
    sbbq %rax, (%rdi)
    decl %edx
    js .Lsub_inplace_done
    movq 8(%rsi), %rax
    sbbq %rax, 8(%rdi)
    decl %edx
    js .Lsub_inplace_done
    movq 16(%rsi), %rax
    sbbq %rax, 16(%rdi)
.Lsub_inplace_done:
    setc %al
    movzbl %al, %eax
    ret
.Lsub_inplace_fixed:
    leaq -4(%rdx), %r8
    movq (%rsi), %rax
    subq %rax, (%rdi)
    movq 8(%rsi), %rax
    sbbq %rax, 8(%rdi)
    movq 16(%rsi), %rax
    sbbq %rax, 16(%rdi)
    movq 24(%rsi), %rax
    sbbq %rax, 24(%rdi)
    decq %r8
    js .Lsub_inplace_done
    movq 32(%rsi), %rax
    sbbq %rax, 32(%rdi)
    movq 40(%rsi), %rax
    sbbq %rax, 40(%rdi)
    movq 48(%rsi), %rax
    sbbq %rax, 48(%rdi)
    movq 56(%rsi), %rax
    sbbq %rax, 56(%rdi)
    jmp .Lsub_inplace_done
    .cfi_endproc
.size numz_words_sub_inplace, .-numz_words_sub_inplace


/* Process the complete common prefix, then share the short kernel's high-tail
 * propagation/copy/normalisation code. Both entries use the same caller-saved
 * registers and untouched entry stack, so the shared tail's unwind state applies.
 */
.p2align 4
.globl numz_words_add_magnitude
.type numz_words_add_magnitude, @function
numz_words_add_magnitude:
    .cfi_startproc
    endbr64
    movq %rcx, %r9
    subq %r8, %rcx
    movq %r8, %r10
    andl $3, %r10d
    shrq $2, %r8
    clc
    jz .Ladd_magnitude_tail
    decq %r8
    jz .Ladd_magnitude_four
.p2align 4
.Ladd_magnitude_eight:
    movq 0(%rsi), %rax
    adcq 0(%rdx), %rax
    movq %rax, 0(%rdi)
    movq 8(%rsi), %rax
    adcq 8(%rdx), %rax
    movq %rax, 8(%rdi)
    movq 16(%rsi), %rax
    adcq 16(%rdx), %rax
    movq %rax, 16(%rdi)
    movq 24(%rsi), %rax
    adcq 24(%rdx), %rax
    movq %rax, 24(%rdi)
    movq 32(%rsi), %rax
    adcq 32(%rdx), %rax
    movq %rax, 32(%rdi)
    movq 40(%rsi), %rax
    adcq 40(%rdx), %rax
    movq %rax, 40(%rdi)
    movq 48(%rsi), %rax
    adcq 48(%rdx), %rax
    movq %rax, 48(%rdi)
    movq 56(%rsi), %rax
    adcq 56(%rdx), %rax
    movq %rax, 56(%rdi)
    leaq 64(%rsi), %rsi
    leaq 64(%rdx), %rdx
    leaq 64(%rdi), %rdi
    decq %r8
    jz .Ladd_magnitude_tail
    decq %r8
    jnz .Ladd_magnitude_eight
.Ladd_magnitude_four:
    movq 0(%rsi), %rax
    adcq 0(%rdx), %rax
    movq %rax, 0(%rdi)
    movq 8(%rsi), %rax
    adcq 8(%rdx), %rax
    movq %rax, 8(%rdi)
    movq 16(%rsi), %rax
    adcq 16(%rdx), %rax
    movq %rax, 16(%rdi)
    movq 24(%rsi), %rax
    adcq 24(%rdx), %rax
    movq %rax, 24(%rdi)
    leaq 32(%rsi), %rsi
    leaq 32(%rdx), %rdx
    leaq 32(%rdi), %rdi
.Ladd_magnitude_tail:
    decl %r10d
    js .Ladd_magnitude_resolved
    movq (%rsi), %rax
    adcq 0(%rdx), %rax
    movq %rax, (%rdi)
    leaq 8(%rsi), %rsi
    leaq 8(%rdi), %rdi
    decl %r10d
    js .Ladd_magnitude_resolved
    movq (%rsi), %rax
    adcq 8(%rdx), %rax
    movq %rax, (%rdi)
    leaq 8(%rsi), %rsi
    leaq 8(%rdi), %rdi
    decl %r10d
    js .Ladd_magnitude_resolved
    movq (%rsi), %rax
    adcq 16(%rdx), %rax
    movq %rax, (%rdi)
    leaq 8(%rsi), %rsi
    leaq 8(%rdi), %rdi
.Ladd_magnitude_resolved:
    movq %rcx, %r10
    decq %r10
    jns .Ladd_short_resolved
    jnc .Ladd_short_done
    movq $1, (%rdi)
    leaq 1(%r9), %rax
    ret
    .cfi_endproc
.size numz_words_add_magnitude, .-numz_words_add_magnitude

/* Process the complete common prefix, then share the short kernel's high-tail
 * propagation/copy/normalisation code. Both entries use the same caller-saved
 * registers and untouched entry stack, so the shared tail's unwind state applies.
 */
.p2align 4
.globl numz_words_sub_magnitude
.type numz_words_sub_magnitude, @function
numz_words_sub_magnitude:
    .cfi_startproc
    endbr64
    testq %rcx, %rcx
    jnz .Lsub_magnitude_nonempty
    xorl %eax, %eax
    ret
.Lsub_magnitude_nonempty:
    movq %rcx, %r9
    movq %rdi, %r11
    subq %r8, %rcx
    movq %r8, %r10
    andl $3, %r10d
    shrq $2, %r8
    clc
    jz .Lsub_magnitude_tail
    decq %r8
    jz .Lsub_magnitude_four
.p2align 4
.Lsub_magnitude_eight:
    movq 0(%rsi), %rax
    sbbq 0(%rdx), %rax
    movq %rax, 0(%rdi)
    movq 8(%rsi), %rax
    sbbq 8(%rdx), %rax
    movq %rax, 8(%rdi)
    movq 16(%rsi), %rax
    sbbq 16(%rdx), %rax
    movq %rax, 16(%rdi)
    movq 24(%rsi), %rax
    sbbq 24(%rdx), %rax
    movq %rax, 24(%rdi)
    movq 32(%rsi), %rax
    sbbq 32(%rdx), %rax
    movq %rax, 32(%rdi)
    movq 40(%rsi), %rax
    sbbq 40(%rdx), %rax
    movq %rax, 40(%rdi)
    movq 48(%rsi), %rax
    sbbq 48(%rdx), %rax
    movq %rax, 48(%rdi)
    movq 56(%rsi), %rax
    sbbq 56(%rdx), %rax
    movq %rax, 56(%rdi)
    leaq 64(%rsi), %rsi
    leaq 64(%rdx), %rdx
    leaq 64(%rdi), %rdi
    decq %r8
    jz .Lsub_magnitude_tail
    decq %r8
    jnz .Lsub_magnitude_eight
.Lsub_magnitude_four:
    movq 0(%rsi), %rax
    sbbq 0(%rdx), %rax
    movq %rax, 0(%rdi)
    movq 8(%rsi), %rax
    sbbq 8(%rdx), %rax
    movq %rax, 8(%rdi)
    movq 16(%rsi), %rax
    sbbq 16(%rdx), %rax
    movq %rax, 16(%rdi)
    movq 24(%rsi), %rax
    sbbq 24(%rdx), %rax
    movq %rax, 24(%rdi)
    leaq 32(%rsi), %rsi
    leaq 32(%rdx), %rdx
    leaq 32(%rdi), %rdi
.Lsub_magnitude_tail:
    decl %r10d
    js .Lsub_magnitude_resolved
    movq (%rsi), %rax
    sbbq 0(%rdx), %rax
    movq %rax, (%rdi)
    leaq 8(%rsi), %rsi
    leaq 8(%rdi), %rdi
    decl %r10d
    js .Lsub_magnitude_resolved
    movq (%rsi), %rax
    sbbq 8(%rdx), %rax
    movq %rax, (%rdi)
    leaq 8(%rsi), %rsi
    leaq 8(%rdi), %rdi
    decl %r10d
    js .Lsub_magnitude_resolved
    movq (%rsi), %rax
    sbbq 16(%rdx), %rax
    movq %rax, (%rdi)
    leaq 8(%rsi), %rsi
    leaq 8(%rdi), %rdi
.Lsub_magnitude_resolved:
    movq %rcx, %r10
    decq %r10
    jns .Lsub_short_resolved
    /* A non-empty balanced prefix leaves its last result in RAX. Avoid
     * reloading that freshly stored word; only cancellation needs a scan. */
    testq %rax, %rax
    jnz .Lsub_short_done
    decq %r9
    jz .Lsub_short_done
    jmp .Lsub_short_normalise
    .cfi_endproc
.size numz_words_sub_magnitude, .-numz_words_sub_magnitude

/* Add a normalised one-to-three-word magnitude and copy its unchanged high tail.
 * rdi = output, rsi = larger words, rdx = smaller words, rcx = larger count,
 * r8 = smaller count. r9 retains the larger count; subtraction retains the
 * output base in r11 for final normalisation. Common tails need no stack frame;
 * tails above 64 words use an ABI-aligned call to the runtime copy implementation.
 */
.p2align 4
.globl numz_words_add_short
.type numz_words_add_short, @function
numz_words_add_short:
    .cfi_startproc
    endbr64
    movq %rcx, %r9
    cmpq $5, %rcx
    jbe .Ladd_short_tiny
    subq %r8, %rcx
    cmpq $1, %r8
    jne .Ladd_short_prefix_many
    movq 0(%rsi), %rax
    addq 0(%rdx), %rax
    movq %rax, 0(%rdi)
    leaq 8(%rsi), %rsi
    leaq 8(%rdi), %rdi
.Ladd_short_resolved:
    /* The strictly longer input always has a first high word. Updating it
     * unconditionally also copies it when the incoming carry is zero. */
.Ladd_short_propagate:
    movq (%rsi), %rax
    adcq $0, %rax
    movq %rax, (%rdi)
    leaq 8(%rsi), %rsi
    leaq 8(%rdi), %rdi
    decq %rcx
    jnc .Ladd_short_copy
    jnz .Ladd_short_propagate
.Ladd_short_overflow:
    movq $1, (%rdi)
    leaq 1(%r9), %rax
    ret
.Ladd_short_copy:
    /* Once carry is clear, an exact large-input alias is already complete,
     * including when no high words remain. Subtraction must still normalise. */
    cmpq %rsi, %rdi
    je .Ladd_short_done
    testq %rcx, %rcx
    jz .Ladd_short_done
    cmpq $64, %rcx
    ja .Ladd_short_large_copy
    cmpq $8, %rcx
    jbe .Ladd_short_eight
    /* A scalar alignment word prevents every fourth vector store crossing a
     * cache-line boundary after an odd-width arithmetic prefix. */
    testb $8, %dil
    jnz .Ladd_short_align_word
.p2align 4
.Ladd_short_copy_loop:
    movdqu 0(%rsi), %xmm0
    movdqu 16(%rsi), %xmm1
    movdqu 32(%rsi), %xmm2
    movdqu 48(%rsi), %xmm3
    movups %xmm0, 0(%rdi)
    movups %xmm1, 16(%rdi)
    movups %xmm2, 32(%rdi)
    movups %xmm3, 48(%rdi)
    leaq 64(%rsi), %rsi
    leaq 64(%rdi), %rdi
    subq $8, %rcx
    cmpq $8, %rcx
    ja .Ladd_short_copy_loop
.Ladd_short_eight:
    cmpq $4, %rcx
    jb .Ladd_short_below_four
    movdqu 0(%rsi), %xmm0
    movdqu 16(%rsi), %xmm1
    movups %xmm0, 0(%rdi)
    movups %xmm1, 16(%rdi)
    je .Ladd_short_done
    cmpq $6, %rcx
    jb .Ladd_short_five
    movdqu 32(%rsi), %xmm0
    movups %xmm0, 32(%rdi)
    je .Ladd_short_done
    cmpq $8, %rcx
    jb .Ladd_short_seven
    movdqu 48(%rsi), %xmm0
    movups %xmm0, 48(%rdi)
    jmp .Ladd_short_done
.Ladd_short_seven:
    movq 48(%rsi), %rax
    movq %rax, 48(%rdi)
    jmp .Ladd_short_done
.Ladd_short_five:
    movq 32(%rsi), %rax
    movq %rax, 32(%rdi)
    jmp .Ladd_short_done
.Ladd_short_below_four:
    cmpq $2, %rcx
    jb .Ladd_short_below_two
    movdqu (%rsi), %xmm0
    movups %xmm0, (%rdi)
    je .Ladd_short_done
    movq 16(%rsi), %rax
    movq %rax, 16(%rdi)
    jmp .Ladd_short_done
.Ladd_short_below_two:
    movq (%rsi), %rax
    movq %rax, (%rdi)
.Ladd_short_done:
    movq %r9, %rax
    ret
/* For totals of two through five words, finish in scalar arithmetic rather
 * than entering the vector-copy decision tree. No word beyond the normalised
 * large magnitude is read, including exact aliases of the short input. */
.p2align 4
.Ladd_short_tiny:
    leaq -2(%r9), %rcx
    leaq -4(%r9), %r10
    movq 0(%rsi), %rax
    addq 0(%rdx), %rax
    movq %rax, 0(%rdi)
    decq %r8
    jz .Ladd_short_tiny_one
    movq 8(%rsi), %rax
    adcq 8(%rdx), %rax
    movq %rax, 8(%rdi)
    decq %r8
    jz .Ladd_short_tiny_two
    movq 16(%rsi), %rax
    adcq 16(%rdx), %rax
    movq %rax, 16(%rdi)
.Ladd_short_tiny_fourth:
    movq 24(%rsi), %rax
    adcq $0, %rax
    movq %rax, 24(%rdi)
    decq %r10
    js .Ladd_short_tiny_done
    movq 32(%rsi), %rax
    adcq $0, %rax
    movq %rax, 32(%rdi)
.Ladd_short_tiny_done:
    jc .Ladd_short_tiny_overflow
    jmp .Ladd_short_done
.p2align 4
.Ladd_short_tiny_one:
    movq 8(%rsi), %rax
    adcq $0, %rax
    movq %rax, 8(%rdi)
    decq %rcx
    js .Ladd_short_tiny_done
    movq 16(%rsi), %rax
    adcq $0, %rax
    movq %rax, 16(%rdi)
    decq %rcx
    js .Ladd_short_tiny_done
    jmp .Ladd_short_tiny_fourth
.p2align 4
.Ladd_short_tiny_two:
    movq 16(%rsi), %rax
    adcq $0, %rax
    movq %rax, 16(%rdi)
    decq %rcx
    jz .Ladd_short_tiny_done
    jmp .Ladd_short_tiny_fourth
.Ladd_short_tiny_overflow:
    movq $1, (%rdi,%r9,8)
    leaq 1(%r9), %rax
    ret
/* Select the common-prefix width before beginning the carry chain. */
.p2align 4
.Ladd_short_prefix_many:
    cmpq $2, %r8
    je .Ladd_short_prefix_two
    movq 0(%rsi), %rax
    addq 0(%rdx), %rax
    movq %rax, 0(%rdi)
    movq 8(%rsi), %rax
    adcq 8(%rdx), %rax
    movq %rax, 8(%rdi)
    movq 16(%rsi), %rax
    adcq 16(%rdx), %rax
    movq %rax, 16(%rdi)
    leaq 24(%rsi), %rsi
    leaq 24(%rdi), %rdi
    jmp .Ladd_short_resolved
.p2align 4
.Ladd_short_prefix_two:
    movq 0(%rsi), %rax
    addq 0(%rdx), %rax
    movq %rax, 0(%rdi)
    movq 8(%rsi), %rax
    adcq 8(%rdx), %rax
    movq %rax, 8(%rdi)
    leaq 16(%rsi), %rsi
    leaq 16(%rdi), %rdi
    jmp .Ladd_short_resolved
.Ladd_short_align_word:
    movq (%rsi), %rax
    movq %rax, (%rdi)
    leaq 8(%rsi), %rsi
    leaq 8(%rdi), %rdi
    decq %rcx
    cmpq $8, %rcx
    jbe .Ladd_short_eight
    jmp .Ladd_short_copy_loop
.Ladd_short_large_copy:
    pushq %r9
    .cfi_adjust_cfa_offset 8
    leaq (,%rcx,8), %rdx
    call memcpy@PLT
    popq %r9
    .cfi_adjust_cfa_offset -8
    jmp .Ladd_short_done
    .cfi_endproc
.size numz_words_add_short, .-numz_words_add_short

/* Subtract a normalised one-to-three-word magnitude and copy its unchanged high tail.
 * rdi = output, rsi = larger words, rdx = smaller words, rcx = larger count,
 * r8 = smaller count. r9 retains the larger count; subtraction retains the
 * output base in r11 for final normalisation. Common tails need no stack frame;
 * tails above 64 words use an ABI-aligned call to the runtime copy implementation.
 * A remaining high tail retains the original non-zero top word, so copying it
 * returns the original length directly. Only borrowing through every remaining
 * word can require normalisation; avoid loading a just-copied word to prove this.
 */
.p2align 4
.globl numz_words_sub_short
.type numz_words_sub_short, @function
numz_words_sub_short:
    .cfi_startproc
    endbr64
    movq %rcx, %r9
    movq %rdi, %r11
    cmpq $5, %rcx
    jbe .Lsub_short_tiny
    subq %r8, %rcx
    cmpq $1, %r8
    jne .Lsub_short_prefix_many
    movq 0(%rsi), %rax
    subq 0(%rdx), %rax
    movq %rax, 0(%rdi)
    leaq 8(%rsi), %rsi
    leaq 8(%rdi), %rdi
.Lsub_short_resolved:
    /* The first high word exists even when no incoming borrow needs resolving. */
.Lsub_short_propagate:
    movq (%rsi), %rax
    sbbq $0, %rax
    movq %rax, (%rdi)
    leaq 8(%rsi), %rsi
    leaq 8(%rdi), %rdi
    decq %rcx
    jnc .Lsub_short_copy
    jnz .Lsub_short_propagate
    jmp .Lsub_short_normalise
.Lsub_short_copy:
    testq %rcx, %rcx
    jz .Lsub_short_normalise
    cmpq %rsi, %rdi
    je .Lsub_short_done
    cmpq $64, %rcx
    ja .Lsub_short_large_copy
    cmpq $8, %rcx
    jbe .Lsub_short_eight
    /* Apply the same aligned packet policy as addition and ordinary copying. */
    testb $8, %dil
    jnz .Lsub_short_align_word
.p2align 4
.Lsub_short_copy_loop:
    movdqu 0(%rsi), %xmm0
    movdqu 16(%rsi), %xmm1
    movdqu 32(%rsi), %xmm2
    movdqu 48(%rsi), %xmm3
    movups %xmm0, 0(%rdi)
    movups %xmm1, 16(%rdi)
    movups %xmm2, 32(%rdi)
    movups %xmm3, 48(%rdi)
    leaq 64(%rsi), %rsi
    leaq 64(%rdi), %rdi
    subq $8, %rcx
    cmpq $8, %rcx
    ja .Lsub_short_copy_loop
.Lsub_short_eight:
    cmpq $4, %rcx
    jb .Lsub_short_below_four
    movdqu 0(%rsi), %xmm0
    movdqu 16(%rsi), %xmm1
    movups %xmm0, 0(%rdi)
    movups %xmm1, 16(%rdi)
    je .Lsub_short_done
    cmpq $6, %rcx
    jb .Lsub_short_five
    movdqu 32(%rsi), %xmm0
    movups %xmm0, 32(%rdi)
    je .Lsub_short_done
    cmpq $8, %rcx
    jb .Lsub_short_seven
    movdqu 48(%rsi), %xmm0
    movups %xmm0, 48(%rdi)
    jmp .Lsub_short_done
.Lsub_short_seven:
    movq 48(%rsi), %rax
    movq %rax, 48(%rdi)
    jmp .Lsub_short_done
.Lsub_short_five:
    movq 32(%rsi), %rax
    movq %rax, 32(%rdi)
    jmp .Lsub_short_done
.Lsub_short_below_four:
    cmpq $2, %rcx
    jb .Lsub_short_below_two
    movdqu (%rsi), %xmm0
    movups %xmm0, (%rdi)
    je .Lsub_short_done
    movq 16(%rsi), %rax
    movq %rax, 16(%rdi)
    jmp .Lsub_short_done
.Lsub_short_below_two:
    movq (%rsi), %rax
    movq %rax, (%rdi)
    jmp .Lsub_short_done
.Lsub_short_normalise:
    cmpq $0, -8(%r11,%r9,8)
    jne .Lsub_short_done
    decq %r9
    jnz .Lsub_short_normalise
.Lsub_short_done:
    movq %r9, %rax
    ret
/* For totals of two through five words, finish in scalar arithmetic rather
 * than entering the vector-copy decision tree. No word beyond the normalised
 * large magnitude is read, including exact aliases of the short input. */
.p2align 4
.Lsub_short_tiny:
    leaq -2(%r9), %rcx
    leaq -4(%r9), %r10
    movq 0(%rsi), %rax
    subq 0(%rdx), %rax
    movq %rax, 0(%rdi)
    decq %r8
    jz .Lsub_short_tiny_one
    movq 8(%rsi), %rax
    sbbq 8(%rdx), %rax
    movq %rax, 8(%rdi)
    decq %r8
    jz .Lsub_short_tiny_two
    movq 16(%rsi), %rax
    sbbq 16(%rdx), %rax
    movq %rax, 16(%rdi)
.Lsub_short_tiny_fourth:
    movq 24(%rsi), %rax
    sbbq $0, %rax
    movq %rax, 24(%rdi)
    decq %r10
    js .Lsub_short_tiny_done
    movq 32(%rsi), %rax
    sbbq $0, %rax
    movq %rax, 32(%rdi)
.Lsub_short_tiny_done:
    testq %rax, %rax
    jnz .Lsub_short_done
    decq %r9
    jz .Lsub_short_done
    jmp .Lsub_short_normalise
.p2align 4
.Lsub_short_tiny_one:
    movq 8(%rsi), %rax
    sbbq $0, %rax
    movq %rax, 8(%rdi)
    decq %rcx
    js .Lsub_short_tiny_done
    movq 16(%rsi), %rax
    sbbq $0, %rax
    movq %rax, 16(%rdi)
    decq %rcx
    js .Lsub_short_tiny_done
    jmp .Lsub_short_tiny_fourth
.p2align 4
.Lsub_short_tiny_two:
    movq 16(%rsi), %rax
    sbbq $0, %rax
    movq %rax, 16(%rdi)
    decq %rcx
    jz .Lsub_short_tiny_done
    jmp .Lsub_short_tiny_fourth
/* Select the common-prefix width before beginning the carry chain. */
.p2align 4
.Lsub_short_prefix_many:
    cmpq $2, %r8
    je .Lsub_short_prefix_two
    movq 0(%rsi), %rax
    subq 0(%rdx), %rax
    movq %rax, 0(%rdi)
    movq 8(%rsi), %rax
    sbbq 8(%rdx), %rax
    movq %rax, 8(%rdi)
    movq 16(%rsi), %rax
    sbbq 16(%rdx), %rax
    movq %rax, 16(%rdi)
    leaq 24(%rsi), %rsi
    leaq 24(%rdi), %rdi
    jmp .Lsub_short_resolved
.p2align 4
.Lsub_short_prefix_two:
    movq 0(%rsi), %rax
    subq 0(%rdx), %rax
    movq %rax, 0(%rdi)
    movq 8(%rsi), %rax
    sbbq 8(%rdx), %rax
    movq %rax, 8(%rdi)
    leaq 16(%rsi), %rsi
    leaq 16(%rdi), %rdi
    jmp .Lsub_short_resolved
.Lsub_short_align_word:
    movq (%rsi), %rax
    movq %rax, (%rdi)
    leaq 8(%rsi), %rsi
    leaq 8(%rdi), %rdi
    decq %rcx
    cmpq $8, %rcx
    jbe .Lsub_short_eight
    jmp .Lsub_short_copy_loop
.Lsub_short_large_copy:
    pushq %r9
    .cfi_adjust_cfa_offset 8
    leaq (,%rcx,8), %rdx
    call memcpy@PLT
    popq %r9
    .cfi_adjust_cfa_offset -8
    jmp .Lsub_short_done
    .cfi_endproc
.size numz_words_sub_short, .-numz_words_sub_short

/* Unit operations enter the shared propagation/copy tails after resolving the
 * first word directly. No constant-word load or generic short-width plan is needed. */
.p2align 4
.globl numz_words_increment
.hidden numz_words_increment
.type numz_words_increment, @function
numz_words_increment:
    .cfi_startproc
    endbr64
    movq %rdx, %r9
    movq %rdx, %rcx
    movq (%rsi), %rax
    addq $1, %rax
    movq %rax, (%rdi)
    leaq 8(%rsi), %rsi
    leaq 8(%rdi), %rdi
    decq %rcx
    jnc .Ladd_short_copy
    jnz .Ladd_short_propagate
    jmp .Ladd_short_overflow
    .cfi_endproc
.size numz_words_increment, .-numz_words_increment

.p2align 4
.globl numz_words_decrement
.hidden numz_words_decrement
.type numz_words_decrement, @function
numz_words_decrement:
    .cfi_startproc
    endbr64
    movq %rdx, %r9
    movq %rdx, %rcx
    movq %rdi, %r11
    movq (%rsi), %rax
    subq $1, %rax
    movq %rax, (%rdi)
    leaq 8(%rsi), %rsi
    leaq 8(%rdi), %rdi
    decq %rcx
    jnc .Lsub_short_copy
    jnz .Lsub_short_propagate
    jmp .Lsub_short_normalise
    .cfi_endproc
.size numz_words_decrement, .-numz_words_decrement

/* Fixed small products sum diagonals in a three-word accumulator. The number
 * of terms in a column is bounded by eight, so 192 bits suffice including the
 * incoming carry. Cache the short operand before publishing columns; the owner
 * supplies disjoint output for these shapes. Rotate accumulator roles between
 * columns rather than copying carry words. Full explicit instructions, no
 * assembler macros, optional instruction sets or per-processor dispatch. */
.p2align 6
.type .Lmul_fixed_five_five, @function
.Lmul_fixed_five_five:
    .cfi_startproc
    pushq %rbx
    .cfi_adjust_cfa_offset 8
    .cfi_offset %rbx, -16
    pushq %r12
    .cfi_adjust_cfa_offset 8
    .cfi_offset %r12, -24
    pushq %r13
    .cfi_adjust_cfa_offset 8
    .cfi_offset %r13, -32
    movq 0(%rcx), %r8
    movq 8(%rcx), %r9
    movq 16(%rcx), %r10
    movq 24(%rcx), %r11
    movq 32(%rcx), %rbx
    xorl %r13d, %r13d
    movq 0(%rsi), %rax
    mulq %r8
    movq %rax, %rcx
    movq %rdx, %r12
    movq %rcx, 0(%rdi)
    xorq %rcx, %rcx
    movq 8(%rsi), %rax
    mulq %r8
    addq %rax, %r12
    adcq %rdx, %r13
    adcq $0, %rcx
    movq 0(%rsi), %rax
    mulq %r9
    addq %rax, %r12
    adcq %rdx, %r13
    adcq $0, %rcx
    movq %r12, 8(%rdi)
    xorq %r12, %r12
    movq 16(%rsi), %rax
    mulq %r8
    addq %rax, %r13
    adcq %rdx, %rcx
    adcq $0, %r12
    movq 8(%rsi), %rax
    mulq %r9
    addq %rax, %r13
    adcq %rdx, %rcx
    adcq $0, %r12
    movq 0(%rsi), %rax
    mulq %r10
    addq %rax, %r13
    adcq %rdx, %rcx
    adcq $0, %r12
    movq %r13, 16(%rdi)
    xorq %r13, %r13
    movq 24(%rsi), %rax
    mulq %r8
    addq %rax, %rcx
    adcq %rdx, %r12
    adcq $0, %r13
    movq 16(%rsi), %rax
    mulq %r9
    addq %rax, %rcx
    adcq %rdx, %r12
    adcq $0, %r13
    movq 8(%rsi), %rax
    mulq %r10
    addq %rax, %rcx
    adcq %rdx, %r12
    adcq $0, %r13
    movq 0(%rsi), %rax
    mulq %r11
    addq %rax, %rcx
    adcq %rdx, %r12
    adcq $0, %r13
    movq %rcx, 24(%rdi)
    xorq %rcx, %rcx
    movq 32(%rsi), %rax
    mulq %r8
    addq %rax, %r12
    adcq %rdx, %r13
    adcq $0, %rcx
    movq 24(%rsi), %rax
    mulq %r9
    addq %rax, %r12
    adcq %rdx, %r13
    adcq $0, %rcx
    movq 16(%rsi), %rax
    mulq %r10
    addq %rax, %r12
    adcq %rdx, %r13
    adcq $0, %rcx
    movq 8(%rsi), %rax
    mulq %r11
    addq %rax, %r12
    adcq %rdx, %r13
    adcq $0, %rcx
    movq 0(%rsi), %rax
    mulq %rbx
    addq %rax, %r12
    adcq %rdx, %r13
    adcq $0, %rcx
    movq %r12, 32(%rdi)
    xorq %r12, %r12
    movq 32(%rsi), %rax
    mulq %r9
    addq %rax, %r13
    adcq %rdx, %rcx
    adcq $0, %r12
    movq 24(%rsi), %rax
    mulq %r10
    addq %rax, %r13
    adcq %rdx, %rcx
    adcq $0, %r12
    movq 16(%rsi), %rax
    mulq %r11
    addq %rax, %r13
    adcq %rdx, %rcx
    adcq $0, %r12
    movq 8(%rsi), %rax
    mulq %rbx
    addq %rax, %r13
    adcq %rdx, %rcx
    adcq $0, %r12
    movq %r13, 40(%rdi)
    xorq %r13, %r13
    movq 32(%rsi), %rax
    mulq %r10
    addq %rax, %rcx
    adcq %rdx, %r12
    adcq $0, %r13
    movq 24(%rsi), %rax
    mulq %r11
    addq %rax, %rcx
    adcq %rdx, %r12
    adcq $0, %r13
    movq 16(%rsi), %rax
    mulq %rbx
    addq %rax, %rcx
    adcq %rdx, %r12
    adcq $0, %r13
    movq %rcx, 48(%rdi)
    xorq %rcx, %rcx
    movq 32(%rsi), %rax
    mulq %r11
    addq %rax, %r12
    adcq %rdx, %r13
    adcq $0, %rcx
    movq 24(%rsi), %rax
    mulq %rbx
    addq %rax, %r12
    adcq %rdx, %r13
    adcq $0, %rcx
    movq %r12, 56(%rdi)
    xorq %r12, %r12
    movq 32(%rsi), %rax
    mulq %rbx
    addq %rax, %r13
    adcq %rdx, %rcx
    adcq $0, %r12
    movq %r13, 64(%rdi)
    movq %rcx, 72(%rdi)
    movq %rcx, %rax
    popq %r13
    .cfi_restore %r13
    .cfi_adjust_cfa_offset -8
    popq %r12
    .cfi_restore %r12
    .cfi_adjust_cfa_offset -8
    popq %rbx
    .cfi_restore %rbx
    .cfi_adjust_cfa_offset -8
    ret
    .cfi_endproc
.size .Lmul_fixed_five_five, .-.Lmul_fixed_five_five

.p2align 4
/* Two four-word windows share the cached multiplier and overlap only in four
 * output words. The lower overlap stays in the leaf red zone until the upper
 * window is complete; the final bounded carry runs through initialised output. */
.type .Lmul_fixed_eight_four, @function
.Lmul_fixed_eight_four:
    .cfi_startproc
    pushq %rbx
    .cfi_adjust_cfa_offset 8
    .cfi_offset %rbx, -16
    pushq %r12
    .cfi_adjust_cfa_offset 8
    .cfi_offset %r12, -24
    pushq %r13
    .cfi_adjust_cfa_offset 8
    .cfi_offset %r13, -32
    pushq %r14
    .cfi_adjust_cfa_offset 8
    .cfi_offset %r14, -40
    pushq %r15
    .cfi_adjust_cfa_offset 8
    .cfi_offset %r15, -48
    movq 0(%rcx), %r8
    movq 8(%rcx), %r9
    movq 16(%rcx), %r10
    movq 24(%rcx), %r11
    xorl %r12d, %r12d
    xorl %r15d, %r15d
    movq 0(%rsi), %rax
    mulq %r8
    movq %rax, %rcx
    movq %rdx, %rbx
    movq 32(%rsi), %rax
    mulq %r8
    movq %rax, %r13
    movq %rdx, %r14
    movq %rcx, 0(%rdi)
    movq %r13, 32(%rdi)
    xorq %rcx, %rcx
    xorq %r13, %r13
    movq 8(%rsi), %rax
    mulq %r8
    addq %rax, %rbx
    adcq %rdx, %r12
    adcq $0, %rcx
    movq 40(%rsi), %rax
    mulq %r8
    addq %rax, %r14
    adcq %rdx, %r15
    adcq $0, %r13
    movq 0(%rsi), %rax
    mulq %r9
    addq %rax, %rbx
    adcq %rdx, %r12
    adcq $0, %rcx
    movq 32(%rsi), %rax
    mulq %r9
    addq %rax, %r14
    adcq %rdx, %r15
    adcq $0, %r13
    movq %rbx, 8(%rdi)
    movq %r14, 40(%rdi)
    xorq %rbx, %rbx
    xorq %r14, %r14
    movq 16(%rsi), %rax
    mulq %r8
    addq %rax, %r12
    adcq %rdx, %rcx
    adcq $0, %rbx
    movq 48(%rsi), %rax
    mulq %r8
    addq %rax, %r15
    adcq %rdx, %r13
    adcq $0, %r14
    movq 8(%rsi), %rax
    mulq %r9
    addq %rax, %r12
    adcq %rdx, %rcx
    adcq $0, %rbx
    movq 40(%rsi), %rax
    mulq %r9
    addq %rax, %r15
    adcq %rdx, %r13
    adcq $0, %r14
    movq 0(%rsi), %rax
    mulq %r10
    addq %rax, %r12
    adcq %rdx, %rcx
    adcq $0, %rbx
    movq 32(%rsi), %rax
    mulq %r10
    addq %rax, %r15
    adcq %rdx, %r13
    adcq $0, %r14
    movq %r12, 16(%rdi)
    movq %r15, 48(%rdi)
    xorq %r12, %r12
    xorq %r15, %r15
    movq 24(%rsi), %rax
    mulq %r8
    addq %rax, %rcx
    adcq %rdx, %rbx
    adcq $0, %r12
    movq 56(%rsi), %rax
    mulq %r8
    addq %rax, %r13
    adcq %rdx, %r14
    adcq $0, %r15
    movq 16(%rsi), %rax
    mulq %r9
    addq %rax, %rcx
    adcq %rdx, %rbx
    adcq $0, %r12
    movq 48(%rsi), %rax
    mulq %r9
    addq %rax, %r13
    adcq %rdx, %r14
    adcq $0, %r15
    movq 8(%rsi), %rax
    mulq %r10
    addq %rax, %rcx
    adcq %rdx, %rbx
    adcq $0, %r12
    movq 40(%rsi), %rax
    mulq %r10
    addq %rax, %r13
    adcq %rdx, %r14
    adcq $0, %r15
    movq 0(%rsi), %rax
    mulq %r11
    addq %rax, %rcx
    adcq %rdx, %rbx
    adcq $0, %r12
    movq 32(%rsi), %rax
    mulq %r11
    addq %rax, %r13
    adcq %rdx, %r14
    adcq $0, %r15
    movq %rcx, 24(%rdi)
    movq %r13, 56(%rdi)
    xorq %rcx, %rcx
    xorq %r13, %r13
    movq 24(%rsi), %rax
    mulq %r9
    addq %rax, %rbx
    adcq %rdx, %r12
    adcq $0, %rcx
    movq 56(%rsi), %rax
    mulq %r9
    addq %rax, %r14
    adcq %rdx, %r15
    adcq $0, %r13
    movq 16(%rsi), %rax
    mulq %r10
    addq %rax, %rbx
    adcq %rdx, %r12
    adcq $0, %rcx
    movq 48(%rsi), %rax
    mulq %r10
    addq %rax, %r14
    adcq %rdx, %r15
    adcq $0, %r13
    movq 8(%rsi), %rax
    mulq %r11
    addq %rax, %rbx
    adcq %rdx, %r12
    adcq $0, %rcx
    movq 40(%rsi), %rax
    mulq %r11
    addq %rax, %r14
    adcq %rdx, %r15
    adcq $0, %r13
    movq %rbx, -32(%rsp)
    movq %r14, 64(%rdi)
    xorq %rbx, %rbx
    xorq %r14, %r14
    movq 24(%rsi), %rax
    mulq %r10
    addq %rax, %r12
    adcq %rdx, %rcx
    adcq $0, %rbx
    movq 56(%rsi), %rax
    mulq %r10
    addq %rax, %r15
    adcq %rdx, %r13
    adcq $0, %r14
    movq 16(%rsi), %rax
    mulq %r11
    addq %rax, %r12
    adcq %rdx, %rcx
    adcq $0, %rbx
    movq 48(%rsi), %rax
    mulq %r11
    addq %rax, %r15
    adcq %rdx, %r13
    adcq $0, %r14
    movq %r12, -24(%rsp)
    movq %r15, 72(%rdi)
    xorq %r12, %r12
    xorq %r15, %r15
    movq 24(%rsi), %rax
    mulq %r11
    addq %rax, %rcx
    adcq %rdx, %rbx
    adcq $0, %r12
    movq 56(%rsi), %rax
    mulq %r11
    addq %rax, %r13
    adcq %rdx, %r14
    adcq $0, %r15
    movq %rcx, -16(%rsp)
    movq %r13, 80(%rdi)
    movq %rbx, -8(%rsp)
    movq %r14, 88(%rdi)
    movq -32(%rsp), %rax
    addq %rax, 32(%rdi)
    movq -24(%rsp), %rax
    adcq %rax, 40(%rdi)
    movq -16(%rsp), %rax
    adcq %rax, 48(%rdi)
    movq -8(%rsp), %rax
    adcq %rax, 56(%rdi)
    adcq $0, 64(%rdi)
    adcq $0, 72(%rdi)
    adcq $0, 80(%rdi)
    adcq $0, 88(%rdi)
    movq 88(%rdi), %rax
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
    popq %rbx
    .cfi_restore %rbx
    .cfi_adjust_cfa_offset -8
    ret
    .cfi_endproc
.size .Lmul_fixed_eight_four, .-.Lmul_fixed_eight_four

.p2align 4
/* Two independent partial diagonals overlap their carry dependencies. Cache
 * four multipliers and read the other four directly; join their bounded sums
 * only once per completed column. The register-save footprint is unchanged. */
.type .Lmul_fixed_eight_eight, @function
.Lmul_fixed_eight_eight:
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
    movq %rcx, %rbp
    movq 0(%rbp), %r8
    movq 8(%rbp), %r9
    movq 16(%rbp), %r10
    movq 24(%rbp), %r11
    xorl %r13d, %r13d
    movq 0(%rsi), %rax
    mulq %r8
    movq %rax, %rcx
    movq %rdx, %r12
    movq %rcx, 0(%rdi)
    xorq %rcx, %rcx
    movq 8(%rsi), %rax
    mulq %r8
    addq %rax, %r12
    adcq %rdx, %r13
    adcq $0, %rcx
    movq 0(%rsi), %rax
    mulq %r9
    addq %rax, %r12
    adcq %rdx, %r13
    adcq $0, %rcx
    movq %r12, 8(%rdi)
    xorq %r12, %r12
    movq 16(%rsi), %rax
    mulq %r8
    addq %rax, %r13
    adcq %rdx, %rcx
    adcq $0, %r12
    movq 8(%rsi), %rax
    mulq %r9
    addq %rax, %r13
    adcq %rdx, %rcx
    adcq $0, %r12
    movq 0(%rsi), %rax
    mulq %r10
    addq %rax, %r13
    adcq %rdx, %rcx
    adcq $0, %r12
    movq %r13, 16(%rdi)
    xorq %r13, %r13
    movq 24(%rsi), %rax
    mulq %r8
    addq %rax, %rcx
    adcq %rdx, %r12
    adcq $0, %r13
    movq 16(%rsi), %rax
    mulq %r9
    addq %rax, %rcx
    adcq %rdx, %r12
    adcq $0, %r13
    movq 8(%rsi), %rax
    mulq %r10
    addq %rax, %rcx
    adcq %rdx, %r12
    adcq $0, %r13
    movq 0(%rsi), %rax
    mulq %r11
    addq %rax, %rcx
    adcq %rdx, %r12
    adcq $0, %r13
    movq %rcx, 24(%rdi)
    xorq %rcx, %rcx
    xorl %r15d, %r15d
    movq 32(%rsi), %rax
    mulq %r8
    addq %rax, %r12
    adcq %rdx, %r13
    adcq $0, %rcx
    movq 0(%rsi), %rax
    mulq 32(%rbp)
    movq %rax, %rbx
    movq %rdx, %r14
    movq 24(%rsi), %rax
    mulq %r9
    addq %rax, %r12
    adcq %rdx, %r13
    adcq $0, %rcx
    movq 16(%rsi), %rax
    mulq %r10
    addq %rax, %r12
    adcq %rdx, %r13
    adcq $0, %rcx
    movq 8(%rsi), %rax
    mulq %r11
    addq %rax, %r12
    adcq %rdx, %r13
    adcq $0, %rcx
    addq %rbx, %r12
    adcq %r14, %r13
    adcq %r15, %rcx
    movq %r12, 32(%rdi)
    xorq %r12, %r12
    xorl %r15d, %r15d
    movq 40(%rsi), %rax
    mulq %r8
    addq %rax, %r13
    adcq %rdx, %rcx
    adcq $0, %r12
    movq 8(%rsi), %rax
    mulq 32(%rbp)
    movq %rax, %rbx
    movq %rdx, %r14
    movq 32(%rsi), %rax
    mulq %r9
    addq %rax, %r13
    adcq %rdx, %rcx
    adcq $0, %r12
    movq 0(%rsi), %rax
    mulq 40(%rbp)
    addq %rax, %rbx
    adcq %rdx, %r14
    adcq $0, %r15
    movq 24(%rsi), %rax
    mulq %r10
    addq %rax, %r13
    adcq %rdx, %rcx
    adcq $0, %r12
    movq 16(%rsi), %rax
    mulq %r11
    addq %rax, %r13
    adcq %rdx, %rcx
    adcq $0, %r12
    addq %rbx, %r13
    adcq %r14, %rcx
    adcq %r15, %r12
    movq %r13, 40(%rdi)
    xorq %r13, %r13
    xorl %r15d, %r15d
    movq 48(%rsi), %rax
    mulq %r8
    addq %rax, %rcx
    adcq %rdx, %r12
    adcq $0, %r13
    movq 16(%rsi), %rax
    mulq 32(%rbp)
    movq %rax, %rbx
    movq %rdx, %r14
    movq 40(%rsi), %rax
    mulq %r9
    addq %rax, %rcx
    adcq %rdx, %r12
    adcq $0, %r13
    movq 8(%rsi), %rax
    mulq 40(%rbp)
    addq %rax, %rbx
    adcq %rdx, %r14
    adcq $0, %r15
    movq 32(%rsi), %rax
    mulq %r10
    addq %rax, %rcx
    adcq %rdx, %r12
    adcq $0, %r13
    movq 0(%rsi), %rax
    mulq 48(%rbp)
    addq %rax, %rbx
    adcq %rdx, %r14
    adcq $0, %r15
    movq 24(%rsi), %rax
    mulq %r11
    addq %rax, %rcx
    adcq %rdx, %r12
    adcq $0, %r13
    addq %rbx, %rcx
    adcq %r14, %r12
    adcq %r15, %r13
    movq %rcx, 48(%rdi)
    xorq %rcx, %rcx
    xorl %r15d, %r15d
    movq 56(%rsi), %rax
    mulq %r8
    addq %rax, %r12
    adcq %rdx, %r13
    adcq $0, %rcx
    movq 24(%rsi), %rax
    mulq 32(%rbp)
    movq %rax, %rbx
    movq %rdx, %r14
    movq 48(%rsi), %rax
    mulq %r9
    addq %rax, %r12
    adcq %rdx, %r13
    adcq $0, %rcx
    movq 16(%rsi), %rax
    mulq 40(%rbp)
    addq %rax, %rbx
    adcq %rdx, %r14
    adcq $0, %r15
    movq 40(%rsi), %rax
    mulq %r10
    addq %rax, %r12
    adcq %rdx, %r13
    adcq $0, %rcx
    movq 8(%rsi), %rax
    mulq 48(%rbp)
    addq %rax, %rbx
    adcq %rdx, %r14
    adcq $0, %r15
    movq 32(%rsi), %rax
    mulq %r11
    addq %rax, %r12
    adcq %rdx, %r13
    adcq $0, %rcx
    movq 0(%rsi), %rax
    mulq 56(%rbp)
    addq %rax, %rbx
    adcq %rdx, %r14
    adcq $0, %r15
    addq %rbx, %r12
    adcq %r14, %r13
    adcq %r15, %rcx
    movq %r12, 56(%rdi)
    xorq %r12, %r12
    xorl %r15d, %r15d
    movq 56(%rsi), %rax
    mulq %r9
    addq %rax, %r13
    adcq %rdx, %rcx
    adcq $0, %r12
    movq 32(%rsi), %rax
    mulq 32(%rbp)
    movq %rax, %rbx
    movq %rdx, %r14
    movq 48(%rsi), %rax
    mulq %r10
    addq %rax, %r13
    adcq %rdx, %rcx
    adcq $0, %r12
    movq 24(%rsi), %rax
    mulq 40(%rbp)
    addq %rax, %rbx
    adcq %rdx, %r14
    adcq $0, %r15
    movq 40(%rsi), %rax
    mulq %r11
    addq %rax, %r13
    adcq %rdx, %rcx
    adcq $0, %r12
    movq 16(%rsi), %rax
    mulq 48(%rbp)
    addq %rax, %rbx
    adcq %rdx, %r14
    adcq $0, %r15
    movq 8(%rsi), %rax
    mulq 56(%rbp)
    addq %rax, %rbx
    adcq %rdx, %r14
    adcq $0, %r15
    addq %rbx, %r13
    adcq %r14, %rcx
    adcq %r15, %r12
    movq %r13, 64(%rdi)
    xorq %r13, %r13
    xorl %r15d, %r15d
    movq 56(%rsi), %rax
    mulq %r10
    addq %rax, %rcx
    adcq %rdx, %r12
    adcq $0, %r13
    movq 40(%rsi), %rax
    mulq 32(%rbp)
    movq %rax, %rbx
    movq %rdx, %r14
    movq 48(%rsi), %rax
    mulq %r11
    addq %rax, %rcx
    adcq %rdx, %r12
    adcq $0, %r13
    movq 32(%rsi), %rax
    mulq 40(%rbp)
    addq %rax, %rbx
    adcq %rdx, %r14
    adcq $0, %r15
    movq 24(%rsi), %rax
    mulq 48(%rbp)
    addq %rax, %rbx
    adcq %rdx, %r14
    adcq $0, %r15
    movq 16(%rsi), %rax
    mulq 56(%rbp)
    addq %rax, %rbx
    adcq %rdx, %r14
    adcq $0, %r15
    addq %rbx, %rcx
    adcq %r14, %r12
    adcq %r15, %r13
    movq %rcx, 72(%rdi)
    xorq %rcx, %rcx
    xorl %r15d, %r15d
    movq 56(%rsi), %rax
    mulq %r11
    addq %rax, %r12
    adcq %rdx, %r13
    adcq $0, %rcx
    movq 48(%rsi), %rax
    mulq 32(%rbp)
    movq %rax, %rbx
    movq %rdx, %r14
    movq 40(%rsi), %rax
    mulq 40(%rbp)
    addq %rax, %rbx
    adcq %rdx, %r14
    adcq $0, %r15
    movq 32(%rsi), %rax
    mulq 48(%rbp)
    addq %rax, %rbx
    adcq %rdx, %r14
    adcq $0, %r15
    movq 24(%rsi), %rax
    mulq 56(%rbp)
    addq %rax, %rbx
    adcq %rdx, %r14
    adcq $0, %r15
    addq %rbx, %r12
    adcq %r14, %r13
    adcq %r15, %rcx
    movq %r12, 80(%rdi)
    xorq %r12, %r12
    xorl %r15d, %r15d
    movq 56(%rsi), %rax
    mulq 32(%rbp)
    movq %rax, %rbx
    movq %rdx, %r14
    movq 48(%rsi), %rax
    mulq 40(%rbp)
    addq %rax, %rbx
    adcq %rdx, %r14
    adcq $0, %r15
    movq 40(%rsi), %rax
    mulq 48(%rbp)
    addq %rax, %rbx
    adcq %rdx, %r14
    adcq $0, %r15
    movq 32(%rsi), %rax
    mulq 56(%rbp)
    addq %rax, %rbx
    adcq %rdx, %r14
    adcq $0, %r15
    addq %rbx, %r13
    adcq %r14, %rcx
    adcq %r15, %r12
    movq %r13, 88(%rdi)
    xorq %r13, %r13
    xorl %r15d, %r15d
    movq 56(%rsi), %rax
    mulq 40(%rbp)
    movq %rax, %rbx
    movq %rdx, %r14
    movq 48(%rsi), %rax
    mulq 48(%rbp)
    addq %rax, %rbx
    adcq %rdx, %r14
    adcq $0, %r15
    movq 40(%rsi), %rax
    mulq 56(%rbp)
    addq %rax, %rbx
    adcq %rdx, %r14
    adcq $0, %r15
    addq %rbx, %rcx
    adcq %r14, %r12
    adcq %r15, %r13
    movq %rcx, 96(%rdi)
    xorq %rcx, %rcx
    xorl %r15d, %r15d
    movq 56(%rsi), %rax
    mulq 48(%rbp)
    movq %rax, %rbx
    movq %rdx, %r14
    movq 48(%rsi), %rax
    mulq 56(%rbp)
    addq %rax, %rbx
    adcq %rdx, %r14
    adcq $0, %r15
    addq %rbx, %r12
    adcq %r14, %r13
    adcq %r15, %rcx
    movq %r12, 104(%rdi)
    xorq %r12, %r12
    xorl %r15d, %r15d
    movq 56(%rsi), %rax
    mulq 56(%rbp)
    movq %rax, %rbx
    movq %rdx, %r14
    addq %rbx, %r13
    adcq %r14, %rcx
    adcq %r15, %r12
    movq %r13, 112(%rdi)
    movq %rcx, 120(%rdi)
    movq %rcx, %rax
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
    .cfi_endproc
.size .Lmul_fixed_eight_eight, .-.Lmul_fixed_eight_eight

/* Build only the off-diagonal triangle, then combine its doubled words with
 * diagonal squares. Initialising the first row directly makes each later row's
 * final carry initialise the next high word; only the two outer zeroes need
 * explicit stores. Final two-word columns combine shift and addition carries.
 * SysV output RDI, input RSI, count RDX. Generic output is disjoint; the fixed
 * paths through nine words capture inputs first and permit exact aliases. */
.p2align 4
.globl numz_words_square
.type numz_words_square, @function
numz_words_square:
    .cfi_startproc
    endbr64
    testq %rdx, %rdx
    jz .Lsquare_empty
    cmpq $1, %rdx
    je .Lsquare_one
    cmpq $19, %rdx
    ja .Lsquare_general
    leaq .Lsquare_fixed_table(%rip), %r11
    movslq -8(%r11,%rdx,4), %rax
    addq %r11, %rax
    jmp *%rax
.Lsquare_general:
    pushq %rbx
    .cfi_adjust_cfa_offset 8
    .cfi_offset %rbx, -16
    pushq %r12
    .cfi_adjust_cfa_offset 8
    .cfi_offset %r12, -24
    pushq %r13
    .cfi_adjust_cfa_offset 8
    .cfi_offset %r13, -32
    pushq %r14
    .cfi_adjust_cfa_offset 8
    .cfi_offset %r14, -40
    pushq %r15
    .cfi_adjust_cfa_offset 8
    .cfi_offset %r15, -48
    movq %rdi, %r12
    movq %rsi, %r13
    movq %rdx, %r14
    movq $0, (%rdi)
    movq (%rsi), %r15
    leaq 8(%rsi), %rcx
    leaq 8(%rdi), %r8
    leaq -1(%rdx), %r9
    xorl %ebx, %ebx
    cmpq $4, %r9
    jb .Lsquare_first_tail
.Lsquare_first_four:
    movq 0(%rcx), %rax
    mulq %r15
    addq %rbx, %rax
    adcq $0, %rdx
    movq %rax, 0(%r8)
    movq %rdx, %rbx
    movq 8(%rcx), %rax
    mulq %r15
    addq %rbx, %rax
    adcq $0, %rdx
    movq %rax, 8(%r8)
    movq %rdx, %rbx
    movq 16(%rcx), %rax
    mulq %r15
    addq %rbx, %rax
    adcq $0, %rdx
    movq %rax, 16(%r8)
    movq %rdx, %rbx
    movq 24(%rcx), %rax
    mulq %r15
    addq %rbx, %rax
    adcq $0, %rdx
    movq %rax, 24(%r8)
    movq %rdx, %rbx
    leaq 32(%rcx), %rcx
    leaq 32(%r8), %r8
    subq $4, %r9
    cmpq $4, %r9
    jae .Lsquare_first_four
.Lsquare_first_tail:
    testq %r9, %r9
    jz .Lsquare_first_done
.Lsquare_first:
    movq (%rcx), %rax
    mulq %r15
    addq %rbx, %rax
    adcq $0, %rdx
    movq %rax, (%r8)
    movq %rdx, %rbx
    leaq 8(%rcx), %rcx
    leaq 8(%r8), %r8
    decq %r9
    jnz .Lsquare_first
.Lsquare_first_done:
    movq %rbx, (%r8)
    movl $1, %r10d
.Lsquare_next_row:
    leaq -1(%r14), %r9
    cmpq %r9, %r10
    jae .Lsquare_diagonal
    movq (%r13,%r10,8), %r15
    leaq 8(%r13,%r10,8), %rcx
    leaq (%r10,%r10), %rax
    leaq 8(%r12,%rax,8), %r8
    subq %r10, %r9
    xorl %ebx, %ebx
    cmpq $4, %r9
    jb .Lsquare_accumulate_tail
.Lsquare_accumulate_four:
    movq 0(%rcx), %rax
    mulq %r15
    addq 0(%r8), %rax
    adcq $0, %rdx
    addq %rbx, %rax
    adcq $0, %rdx
    movq %rax, 0(%r8)
    movq %rdx, %rbx
    movq 8(%rcx), %rax
    mulq %r15
    addq 8(%r8), %rax
    adcq $0, %rdx
    addq %rbx, %rax
    adcq $0, %rdx
    movq %rax, 8(%r8)
    movq %rdx, %rbx
    movq 16(%rcx), %rax
    mulq %r15
    addq 16(%r8), %rax
    adcq $0, %rdx
    addq %rbx, %rax
    adcq $0, %rdx
    movq %rax, 16(%r8)
    movq %rdx, %rbx
    movq 24(%rcx), %rax
    mulq %r15
    addq 24(%r8), %rax
    adcq $0, %rdx
    addq %rbx, %rax
    adcq $0, %rdx
    movq %rax, 24(%r8)
    movq %rdx, %rbx
    leaq 32(%rcx), %rcx
    leaq 32(%r8), %r8
    subq $4, %r9
    cmpq $4, %r9
    jae .Lsquare_accumulate_four
.Lsquare_accumulate_tail:
    testq %r9, %r9
    jz .Lsquare_accumulate_done
.Lsquare_accumulate:
    movq (%rcx), %rax
    mulq %r15
    addq (%r8), %rax
    adcq $0, %rdx
    addq %rbx, %rax
    adcq $0, %rdx
    movq %rax, (%r8)
    movq %rdx, %rbx
    leaq 8(%rcx), %rcx
    leaq 8(%r8), %r8
    decq %r9
    jnz .Lsquare_accumulate
.Lsquare_accumulate_done:
    movq %rbx, (%r8)
    incq %r10
    jmp .Lsquare_next_row
.Lsquare_diagonal:
    leaq (%r14,%r14), %rax
    movq $0, -8(%r12,%rax,8)
    movq %r12, %rdi
    movq %r13, %rsi
    xorl %r11d, %r11d
.Lsquare_combine:
    movq (%rsi), %rax
    mulq %rax
    movq (%rdi), %r8
    movq 8(%rdi), %r9
    xorl %r10d, %r10d
    addq %r8, %r8
    adcq %r9, %r9
    setc %r10b
    addq %r11, %rax
    adcq $0, %rdx
    addq %r8, %rax
    adcq %r9, %rdx
    adcq $0, %r10
    movq %rax, (%rdi)
    movq %rdx, 8(%rdi)
    movq %r10, %r11
    leaq 8(%rsi), %rsi
    leaq 16(%rdi), %rdi
    decq %r14
    jnz .Lsquare_combine
    movq %rdx, %rax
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
    popq %rbx
    .cfi_restore %rbx
    .cfi_adjust_cfa_offset -8
    ret
.Lsquare_empty:
    xorl %eax, %eax
    ret
.Lsquare_one:
    movq (%rsi), %rax
    mulq %rax
    movq %rax, (%rdi)
    movq %rdx, 8(%rdi)
    movq %rdx, %rax
    ret
    .cfi_endproc
.size numz_words_square, .-numz_words_square

/* Symmetric short squares capture every input word before any output store.
 * Counts2..5 double each off-diagonal product, including its129th bit; counts6..9
 * double the completed off-diagonal sum while adding diagonal squares. A
 * three-word accumulator covers every column. All counts2..9 are represented,
 * not merely the benchmark lengths. There are no assembler macros. */
.p2align 6
.type .Lsquare_fixed_2, @function
.Lsquare_fixed_2:
    .cfi_startproc
    endbr64
    pushq %r13
    .cfi_adjust_cfa_offset 8
    .cfi_offset %r13, -16
    movq 0(%rsi), %r8
    movq 8(%rsi), %r9
    xorl %r13d, %r13d
    movq %r8, %rax
    mulq %r8
    movq %rax, %rsi
    movq %rdx, %rcx
    movq %rsi, 0(%rdi)
    xorq %rsi, %rsi
    movq %r8, %rax
    mulq %r9
    addq %rax, %rax
    adcq %rdx, %rdx
    adcq $0, %rsi
    addq %rax, %rcx
    adcq %rdx, %r13
    adcq $0, %rsi
    movq %rcx, 8(%rdi)
    xorq %rcx, %rcx
    movq %r9, %rax
    mulq %r9
    addq %rax, %r13
    adcq %rdx, %rsi
    adcq $0, %rcx
    movq %r13, 16(%rdi)
    movq %rsi, 24(%rdi)
    movq %rsi, %rax
    popq %r13
    .cfi_restore %r13
    .cfi_adjust_cfa_offset -8
    ret
    .cfi_endproc
.size .Lsquare_fixed_2, .-.Lsquare_fixed_2

.p2align 6
.type .Lsquare_fixed_3, @function
.Lsquare_fixed_3:
    .cfi_startproc
    endbr64
    pushq %r13
    .cfi_adjust_cfa_offset 8
    .cfi_offset %r13, -16
    movq 0(%rsi), %r8
    movq 8(%rsi), %r9
    movq 16(%rsi), %r10
    xorl %r13d, %r13d
    movq %r8, %rax
    mulq %r8
    movq %rax, %rsi
    movq %rdx, %rcx
    movq %rsi, 0(%rdi)
    xorq %rsi, %rsi
    movq %r8, %rax
    mulq %r9
    addq %rax, %rax
    adcq %rdx, %rdx
    adcq $0, %rsi
    addq %rax, %rcx
    adcq %rdx, %r13
    adcq $0, %rsi
    movq %rcx, 8(%rdi)
    xorq %rcx, %rcx
    movq %r8, %rax
    mulq %r10
    addq %rax, %rax
    adcq %rdx, %rdx
    adcq $0, %rcx
    addq %rax, %r13
    adcq %rdx, %rsi
    adcq $0, %rcx
    movq %r9, %rax
    mulq %r9
    addq %rax, %r13
    adcq %rdx, %rsi
    adcq $0, %rcx
    movq %r13, 16(%rdi)
    xorq %r13, %r13
    movq %r9, %rax
    mulq %r10
    addq %rax, %rax
    adcq %rdx, %rdx
    adcq $0, %r13
    addq %rax, %rsi
    adcq %rdx, %rcx
    adcq $0, %r13
    movq %rsi, 24(%rdi)
    xorq %rsi, %rsi
    movq %r10, %rax
    mulq %r10
    addq %rax, %rcx
    adcq %rdx, %r13
    adcq $0, %rsi
    movq %rcx, 32(%rdi)
    movq %r13, 40(%rdi)
    movq %r13, %rax
    popq %r13
    .cfi_restore %r13
    .cfi_adjust_cfa_offset -8
    ret
    .cfi_endproc
.size .Lsquare_fixed_3, .-.Lsquare_fixed_3

/* Capture the input before any store, so exact aliases remain valid. The six
 * off-diagonal products form one six-word triangle. Double that triangle once
 * and add it to the four independent diagonal squares, retaining every carry. */
.p2align 4
.globl numz_words_square_four
.hidden numz_words_square_four
.type numz_words_square_four, @function
numz_words_square_four:
    .cfi_startproc
    endbr64
    pushq %r12
    .cfi_adjust_cfa_offset 8
    .cfi_offset %r12, -16
    pushq %r13
    .cfi_adjust_cfa_offset 8
    .cfi_offset %r13, -24
    movq 0(%rsi), %r8
    movq 8(%rsi), %r9
    movq 16(%rsi), %r10
    movq 24(%rsi), %r11
    /* Independent diagonal products occupy their final even columns. */
    movq %r8, %rax
    mulq %r8
    movq %rax, 0(%rdi)
    movq %rdx, 8(%rdi)
    movq %r9, %rax
    mulq %r9
    movq %rax, 16(%rdi)
    movq %rdx, 24(%rdi)
    movq %r10, %rax
    mulq %r10
    movq %rax, 32(%rdi)
    movq %rdx, 40(%rdi)
    movq %r11, %rax
    mulq %r11
    movq %rax, 48(%rdi)
    movq %rdx, 56(%rdi)
    /* Accumulate columns 1..6 of the undoubled upper triangle. */
    movq %r8, %rax
    mulq %r9
    movq %rax, %rsi
    movq %rdx, %rcx
    movq %r8, %rax
    mulq %r10
    addq %rax, %rcx
    adcq $0, %rdx
    movq %rdx, %r12
    movq %r8, %rax
    mulq %r11
    addq %rax, %r12
    adcq $0, %rdx
    movq %rdx, %r13
    movq %r9, %rax
    mulq %r10
    addq %rax, %r12
    adcq %rdx, %r13
    setc %r8b
    movzbl %r8b, %r8d
    movq %r9, %rax
    mulq %r11
    addq %rax, %r13
    adcq %rdx, %r8
    setc %r9b
    movzbl %r9b, %r9d
    movq %r10, %rax
    mulq %r11
    addq %rax, %r8
    adcq %rdx, %r9
    /* Doubling needs one carry chain rather than one per cross-product. */
    xorl %r10d, %r10d
    addq %rsi, %rsi
    adcq %rcx, %rcx
    adcq %r12, %r12
    adcq %r13, %r13
    adcq %r8, %r8
    adcq %r9, %r9
    adcq $0, %r10
    movq 56(%rdi), %rax
    addq %rsi, 8(%rdi)
    adcq %rcx, 16(%rdi)
    adcq %r12, 24(%rdi)
    adcq %r13, 32(%rdi)
    adcq %r8, 40(%rdi)
    adcq %r9, 48(%rdi)
    adcq %r10, %rax
    movq %rax, 56(%rdi)
    popq %r13
    .cfi_restore %r13
    .cfi_adjust_cfa_offset -8
    popq %r12
    .cfi_restore %r12
    .cfi_adjust_cfa_offset -8
    ret
    .cfi_endproc
.size numz_words_square_four, .-numz_words_square_four

.p2align 6
.type .Lsquare_fixed_5, @function
.Lsquare_fixed_5:
    .cfi_startproc
    endbr64
    pushq %rbx
    .cfi_adjust_cfa_offset 8
    .cfi_offset %rbx, -16
    pushq %r13
    .cfi_adjust_cfa_offset 8
    .cfi_offset %r13, -24
    movq 0(%rsi), %r8
    movq 8(%rsi), %r9
    movq 16(%rsi), %r10
    movq 24(%rsi), %r11
    movq 32(%rsi), %rbx
    xorl %r13d, %r13d
    movq %r8, %rax
    mulq %r8
    movq %rax, %rsi
    movq %rdx, %rcx
    movq %rsi, 0(%rdi)
    xorq %rsi, %rsi
    movq %r8, %rax
    mulq %r9
    addq %rax, %rax
    adcq %rdx, %rdx
    adcq $0, %rsi
    addq %rax, %rcx
    adcq %rdx, %r13
    adcq $0, %rsi
    movq %rcx, 8(%rdi)
    xorq %rcx, %rcx
    movq %r8, %rax
    mulq %r10
    addq %rax, %rax
    adcq %rdx, %rdx
    adcq $0, %rcx
    addq %rax, %r13
    adcq %rdx, %rsi
    adcq $0, %rcx
    movq %r9, %rax
    mulq %r9
    addq %rax, %r13
    adcq %rdx, %rsi
    adcq $0, %rcx
    movq %r13, 16(%rdi)
    xorq %r13, %r13
    movq %r8, %rax
    mulq %r11
    addq %rax, %rax
    adcq %rdx, %rdx
    adcq $0, %r13
    addq %rax, %rsi
    adcq %rdx, %rcx
    adcq $0, %r13
    movq %r9, %rax
    mulq %r10
    addq %rax, %rax
    adcq %rdx, %rdx
    adcq $0, %r13
    addq %rax, %rsi
    adcq %rdx, %rcx
    adcq $0, %r13
    movq %rsi, 24(%rdi)
    xorq %rsi, %rsi
    movq %r8, %rax
    mulq %rbx
    addq %rax, %rax
    adcq %rdx, %rdx
    adcq $0, %rsi
    addq %rax, %rcx
    adcq %rdx, %r13
    adcq $0, %rsi
    movq %r9, %rax
    mulq %r11
    addq %rax, %rax
    adcq %rdx, %rdx
    adcq $0, %rsi
    addq %rax, %rcx
    adcq %rdx, %r13
    adcq $0, %rsi
    movq %r10, %rax
    mulq %r10
    addq %rax, %rcx
    adcq %rdx, %r13
    adcq $0, %rsi
    movq %rcx, 32(%rdi)
    xorq %rcx, %rcx
    movq %r9, %rax
    mulq %rbx
    addq %rax, %rax
    adcq %rdx, %rdx
    adcq $0, %rcx
    addq %rax, %r13
    adcq %rdx, %rsi
    adcq $0, %rcx
    movq %r10, %rax
    mulq %r11
    addq %rax, %rax
    adcq %rdx, %rdx
    adcq $0, %rcx
    addq %rax, %r13
    adcq %rdx, %rsi
    adcq $0, %rcx
    movq %r13, 40(%rdi)
    xorq %r13, %r13
    movq %r10, %rax
    mulq %rbx
    addq %rax, %rax
    adcq %rdx, %rdx
    adcq $0, %r13
    addq %rax, %rsi
    adcq %rdx, %rcx
    adcq $0, %r13
    movq %r11, %rax
    mulq %r11
    addq %rax, %rsi
    adcq %rdx, %rcx
    adcq $0, %r13
    movq %rsi, 48(%rdi)
    xorq %rsi, %rsi
    movq %r11, %rax
    mulq %rbx
    addq %rax, %rax
    adcq %rdx, %rdx
    adcq $0, %rsi
    addq %rax, %rcx
    adcq %rdx, %r13
    adcq $0, %rsi
    movq %rcx, 56(%rdi)
    xorq %rcx, %rcx
    movq %rbx, %rax
    mulq %rbx
    addq %rax, %r13
    adcq %rdx, %rsi
    adcq $0, %rcx
    movq %r13, 64(%rdi)
    movq %rsi, 72(%rdi)
    movq %rsi, %rax
    popq %r13
    .cfi_restore %r13
    .cfi_adjust_cfa_offset -8
    popq %rbx
    .cfi_restore %rbx
    .cfi_adjust_cfa_offset -8
    ret
    .cfi_endproc
.size .Lsquare_fixed_5, .-.Lsquare_fixed_5

.p2align 6
.type .Lsquare_fixed_6, @function
.Lsquare_fixed_6:
    .cfi_startproc
    endbr64
    pushq %rbx
    .cfi_adjust_cfa_offset 8
    .cfi_offset %rbx, -16
    pushq %rbp
    .cfi_adjust_cfa_offset 8
    .cfi_offset %rbp, -24
    pushq %r13
    .cfi_adjust_cfa_offset 8
    .cfi_offset %r13, -32
    movq 0(%rsi), %r8
    movq 8(%rsi), %r9
    movq 16(%rsi), %r10
    movq 24(%rsi), %r11
    movq 32(%rsi), %rbx
    movq 40(%rsi), %rbp
    xorl %esi, %esi
    xorl %ecx, %ecx
    xorl %r13d, %r13d
    movq %rsi, 0(%rdi)
    xorq %rsi, %rsi
    movq %r8, %rax
    mulq %r9
    movq %rax, %rcx
    movq %rdx, %r13
    movq %rcx, 8(%rdi)
    xorq %rcx, %rcx
    movq %r8, %rax
    mulq %r10
    addq %rax, %r13
    adcq %rdx, %rsi
    adcq $0, %rcx
    movq %r13, 16(%rdi)
    xorq %r13, %r13
    movq %r8, %rax
    mulq %r11
    addq %rax, %rsi
    adcq %rdx, %rcx
    adcq $0, %r13
    movq %r9, %rax
    mulq %r10
    addq %rax, %rsi
    adcq %rdx, %rcx
    adcq $0, %r13
    movq %rsi, 24(%rdi)
    xorq %rsi, %rsi
    movq %r8, %rax
    mulq %rbx
    addq %rax, %rcx
    adcq %rdx, %r13
    adcq $0, %rsi
    movq %r9, %rax
    mulq %r11
    addq %rax, %rcx
    adcq %rdx, %r13
    adcq $0, %rsi
    movq %rcx, 32(%rdi)
    xorq %rcx, %rcx
    movq %r8, %rax
    mulq %rbp
    addq %rax, %r13
    adcq %rdx, %rsi
    adcq $0, %rcx
    movq %r9, %rax
    mulq %rbx
    addq %rax, %r13
    adcq %rdx, %rsi
    adcq $0, %rcx
    movq %r10, %rax
    mulq %r11
    addq %rax, %r13
    adcq %rdx, %rsi
    adcq $0, %rcx
    movq %r13, 40(%rdi)
    xorq %r13, %r13
    movq %r9, %rax
    mulq %rbp
    addq %rax, %rsi
    adcq %rdx, %rcx
    adcq $0, %r13
    movq %r10, %rax
    mulq %rbx
    addq %rax, %rsi
    adcq %rdx, %rcx
    adcq $0, %r13
    movq %rsi, 48(%rdi)
    xorq %rsi, %rsi
    movq %r10, %rax
    mulq %rbp
    addq %rax, %rcx
    adcq %rdx, %r13
    adcq $0, %rsi
    movq %r11, %rax
    mulq %rbx
    addq %rax, %rcx
    adcq %rdx, %r13
    adcq $0, %rsi
    movq %rcx, 56(%rdi)
    xorq %rcx, %rcx
    movq %r11, %rax
    mulq %rbp
    addq %rax, %r13
    adcq %rdx, %rsi
    adcq $0, %rcx
    movq %r13, 64(%rdi)
    xorq %r13, %r13
    movq %rbx, %rax
    mulq %rbp
    addq %rax, %rsi
    adcq %rdx, %rcx
    adcq $0, %r13
    movq %rsi, 72(%rdi)
    xorq %rsi, %rsi
    movq %rcx, 80(%rdi)
    movq $0, 88(%rdi)
    xorl %r13d, %r13d
    movq %r8, %rax
    mulq %rax
    movq 0(%rdi), %rsi
    movq 8(%rdi), %rcx
    xorl %r8d, %r8d
    addq %rsi, %rsi
    adcq %rcx, %rcx
    setc %r8b
    addq %r13, %rax
    adcq $0, %rdx
    addq %rsi, %rax
    adcq %rcx, %rdx
    adcq $0, %r8
    movq %rax, 0(%rdi)
    movq %rdx, 8(%rdi)
    movq %r8, %r13
    movq %r9, %rax
    mulq %rax
    movq 16(%rdi), %rsi
    movq 24(%rdi), %rcx
    xorl %r8d, %r8d
    addq %rsi, %rsi
    adcq %rcx, %rcx
    setc %r8b
    addq %r13, %rax
    adcq $0, %rdx
    addq %rsi, %rax
    adcq %rcx, %rdx
    adcq $0, %r8
    movq %rax, 16(%rdi)
    movq %rdx, 24(%rdi)
    movq %r8, %r13
    movq %r10, %rax
    mulq %rax
    movq 32(%rdi), %rsi
    movq 40(%rdi), %rcx
    xorl %r8d, %r8d
    addq %rsi, %rsi
    adcq %rcx, %rcx
    setc %r8b
    addq %r13, %rax
    adcq $0, %rdx
    addq %rsi, %rax
    adcq %rcx, %rdx
    adcq $0, %r8
    movq %rax, 32(%rdi)
    movq %rdx, 40(%rdi)
    movq %r8, %r13
    movq %r11, %rax
    mulq %rax
    movq 48(%rdi), %rsi
    movq 56(%rdi), %rcx
    xorl %r8d, %r8d
    addq %rsi, %rsi
    adcq %rcx, %rcx
    setc %r8b
    addq %r13, %rax
    adcq $0, %rdx
    addq %rsi, %rax
    adcq %rcx, %rdx
    adcq $0, %r8
    movq %rax, 48(%rdi)
    movq %rdx, 56(%rdi)
    movq %r8, %r13
    movq %rbx, %rax
    mulq %rax
    movq 64(%rdi), %rsi
    movq 72(%rdi), %rcx
    xorl %r8d, %r8d
    addq %rsi, %rsi
    adcq %rcx, %rcx
    setc %r8b
    addq %r13, %rax
    adcq $0, %rdx
    addq %rsi, %rax
    adcq %rcx, %rdx
    adcq $0, %r8
    movq %rax, 64(%rdi)
    movq %rdx, 72(%rdi)
    movq %r8, %r13
    movq %rbp, %rax
    mulq %rax
    movq 80(%rdi), %rsi
    movq 88(%rdi), %rcx
    xorl %r8d, %r8d
    addq %rsi, %rsi
    adcq %rcx, %rcx
    setc %r8b
    addq %r13, %rax
    adcq $0, %rdx
    addq %rsi, %rax
    adcq %rcx, %rdx
    adcq $0, %r8
    movq %rax, 80(%rdi)
    movq %rdx, 88(%rdi)
    movq %r8, %r13
    movq %rdx, %rax
    popq %r13
    .cfi_restore %r13
    .cfi_adjust_cfa_offset -8
    popq %rbp
    .cfi_restore %rbp
    .cfi_adjust_cfa_offset -8
    popq %rbx
    .cfi_restore %rbx
    .cfi_adjust_cfa_offset -8
    ret
    .cfi_endproc
.size .Lsquare_fixed_6, .-.Lsquare_fixed_6

.p2align 6
.type .Lsquare_fixed_7, @function
.Lsquare_fixed_7:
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
    movq 0(%rsi), %r8
    movq 8(%rsi), %r9
    movq 16(%rsi), %r10
    movq 24(%rsi), %r11
    movq 32(%rsi), %rbx
    movq 40(%rsi), %rbp
    movq 48(%rsi), %r12
    xorl %esi, %esi
    xorl %ecx, %ecx
    xorl %r13d, %r13d
    movq %rsi, 0(%rdi)
    xorq %rsi, %rsi
    movq %r8, %rax
    mulq %r9
    movq %rax, %rcx
    movq %rdx, %r13
    movq %rcx, 8(%rdi)
    xorq %rcx, %rcx
    movq %r8, %rax
    mulq %r10
    addq %rax, %r13
    adcq %rdx, %rsi
    adcq $0, %rcx
    movq %r13, 16(%rdi)
    xorq %r13, %r13
    movq %r8, %rax
    mulq %r11
    addq %rax, %rsi
    adcq %rdx, %rcx
    adcq $0, %r13
    movq %r9, %rax
    mulq %r10
    addq %rax, %rsi
    adcq %rdx, %rcx
    adcq $0, %r13
    movq %rsi, 24(%rdi)
    xorq %rsi, %rsi
    movq %r8, %rax
    mulq %rbx
    addq %rax, %rcx
    adcq %rdx, %r13
    adcq $0, %rsi
    movq %r9, %rax
    mulq %r11
    addq %rax, %rcx
    adcq %rdx, %r13
    adcq $0, %rsi
    movq %rcx, 32(%rdi)
    xorq %rcx, %rcx
    movq %r8, %rax
    mulq %rbp
    addq %rax, %r13
    adcq %rdx, %rsi
    adcq $0, %rcx
    movq %r9, %rax
    mulq %rbx
    addq %rax, %r13
    adcq %rdx, %rsi
    adcq $0, %rcx
    movq %r10, %rax
    mulq %r11
    addq %rax, %r13
    adcq %rdx, %rsi
    adcq $0, %rcx
    movq %r13, 40(%rdi)
    xorq %r13, %r13
    movq %r8, %rax
    mulq %r12
    addq %rax, %rsi
    adcq %rdx, %rcx
    adcq $0, %r13
    movq %r9, %rax
    mulq %rbp
    addq %rax, %rsi
    adcq %rdx, %rcx
    adcq $0, %r13
    movq %r10, %rax
    mulq %rbx
    addq %rax, %rsi
    adcq %rdx, %rcx
    adcq $0, %r13
    movq %rsi, 48(%rdi)
    xorq %rsi, %rsi
    movq %r9, %rax
    mulq %r12
    addq %rax, %rcx
    adcq %rdx, %r13
    adcq $0, %rsi
    movq %r10, %rax
    mulq %rbp
    addq %rax, %rcx
    adcq %rdx, %r13
    adcq $0, %rsi
    movq %r11, %rax
    mulq %rbx
    addq %rax, %rcx
    adcq %rdx, %r13
    adcq $0, %rsi
    movq %rcx, 56(%rdi)
    xorq %rcx, %rcx
    movq %r10, %rax
    mulq %r12
    addq %rax, %r13
    adcq %rdx, %rsi
    adcq $0, %rcx
    movq %r11, %rax
    mulq %rbp
    addq %rax, %r13
    adcq %rdx, %rsi
    adcq $0, %rcx
    movq %r13, 64(%rdi)
    xorq %r13, %r13
    movq %r11, %rax
    mulq %r12
    addq %rax, %rsi
    adcq %rdx, %rcx
    adcq $0, %r13
    movq %rbx, %rax
    mulq %rbp
    addq %rax, %rsi
    adcq %rdx, %rcx
    adcq $0, %r13
    movq %rsi, 72(%rdi)
    xorq %rsi, %rsi
    movq %rbx, %rax
    mulq %r12
    addq %rax, %rcx
    adcq %rdx, %r13
    adcq $0, %rsi
    movq %rcx, 80(%rdi)
    xorq %rcx, %rcx
    movq %rbp, %rax
    mulq %r12
    addq %rax, %r13
    adcq %rdx, %rsi
    adcq $0, %rcx
    movq %r13, 88(%rdi)
    xorq %r13, %r13
    movq %rsi, 96(%rdi)
    movq $0, 104(%rdi)
    xorl %r13d, %r13d
    movq %r8, %rax
    mulq %rax
    movq 0(%rdi), %rsi
    movq 8(%rdi), %rcx
    xorl %r8d, %r8d
    addq %rsi, %rsi
    adcq %rcx, %rcx
    setc %r8b
    addq %r13, %rax
    adcq $0, %rdx
    addq %rsi, %rax
    adcq %rcx, %rdx
    adcq $0, %r8
    movq %rax, 0(%rdi)
    movq %rdx, 8(%rdi)
    movq %r8, %r13
    movq %r9, %rax
    mulq %rax
    movq 16(%rdi), %rsi
    movq 24(%rdi), %rcx
    xorl %r8d, %r8d
    addq %rsi, %rsi
    adcq %rcx, %rcx
    setc %r8b
    addq %r13, %rax
    adcq $0, %rdx
    addq %rsi, %rax
    adcq %rcx, %rdx
    adcq $0, %r8
    movq %rax, 16(%rdi)
    movq %rdx, 24(%rdi)
    movq %r8, %r13
    movq %r10, %rax
    mulq %rax
    movq 32(%rdi), %rsi
    movq 40(%rdi), %rcx
    xorl %r8d, %r8d
    addq %rsi, %rsi
    adcq %rcx, %rcx
    setc %r8b
    addq %r13, %rax
    adcq $0, %rdx
    addq %rsi, %rax
    adcq %rcx, %rdx
    adcq $0, %r8
    movq %rax, 32(%rdi)
    movq %rdx, 40(%rdi)
    movq %r8, %r13
    movq %r11, %rax
    mulq %rax
    movq 48(%rdi), %rsi
    movq 56(%rdi), %rcx
    xorl %r8d, %r8d
    addq %rsi, %rsi
    adcq %rcx, %rcx
    setc %r8b
    addq %r13, %rax
    adcq $0, %rdx
    addq %rsi, %rax
    adcq %rcx, %rdx
    adcq $0, %r8
    movq %rax, 48(%rdi)
    movq %rdx, 56(%rdi)
    movq %r8, %r13
    movq %rbx, %rax
    mulq %rax
    movq 64(%rdi), %rsi
    movq 72(%rdi), %rcx
    xorl %r8d, %r8d
    addq %rsi, %rsi
    adcq %rcx, %rcx
    setc %r8b
    addq %r13, %rax
    adcq $0, %rdx
    addq %rsi, %rax
    adcq %rcx, %rdx
    adcq $0, %r8
    movq %rax, 64(%rdi)
    movq %rdx, 72(%rdi)
    movq %r8, %r13
    movq %rbp, %rax
    mulq %rax
    movq 80(%rdi), %rsi
    movq 88(%rdi), %rcx
    xorl %r8d, %r8d
    addq %rsi, %rsi
    adcq %rcx, %rcx
    setc %r8b
    addq %r13, %rax
    adcq $0, %rdx
    addq %rsi, %rax
    adcq %rcx, %rdx
    adcq $0, %r8
    movq %rax, 80(%rdi)
    movq %rdx, 88(%rdi)
    movq %r8, %r13
    movq %r12, %rax
    mulq %rax
    movq 96(%rdi), %rsi
    movq 104(%rdi), %rcx
    xorl %r8d, %r8d
    addq %rsi, %rsi
    adcq %rcx, %rcx
    setc %r8b
    addq %r13, %rax
    adcq $0, %rdx
    addq %rsi, %rax
    adcq %rcx, %rdx
    adcq $0, %r8
    movq %rax, 96(%rdi)
    movq %rdx, 104(%rdi)
    movq %r8, %r13
    movq %rdx, %rax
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
.size .Lsquare_fixed_7, .-.Lsquare_fixed_7

.p2align 6
.type .Lsquare_fixed_8, @function
.Lsquare_fixed_8:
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
    movq 0(%rsi), %r8
    movq 8(%rsi), %r9
    movq 16(%rsi), %r10
    movq 24(%rsi), %r11
    movq 32(%rsi), %rbx
    movq 40(%rsi), %rbp
    movq 48(%rsi), %r12
    movq 56(%rsi), %r14
    xorl %esi, %esi
    xorl %ecx, %ecx
    xorl %r13d, %r13d
    movq %rsi, 0(%rdi)
    xorq %rsi, %rsi
    movq %r8, %rax
    mulq %r9
    movq %rax, %rcx
    movq %rdx, %r13
    movq %rcx, 8(%rdi)
    xorq %rcx, %rcx
    movq %r8, %rax
    mulq %r10
    addq %rax, %r13
    adcq %rdx, %rsi
    adcq $0, %rcx
    movq %r13, 16(%rdi)
    xorq %r13, %r13
    movq %r8, %rax
    mulq %r11
    addq %rax, %rsi
    adcq %rdx, %rcx
    adcq $0, %r13
    movq %r9, %rax
    mulq %r10
    addq %rax, %rsi
    adcq %rdx, %rcx
    adcq $0, %r13
    movq %rsi, 24(%rdi)
    xorq %rsi, %rsi
    movq %r8, %rax
    mulq %rbx
    addq %rax, %rcx
    adcq %rdx, %r13
    adcq $0, %rsi
    movq %r9, %rax
    mulq %r11
    addq %rax, %rcx
    adcq %rdx, %r13
    adcq $0, %rsi
    movq %rcx, 32(%rdi)
    xorq %rcx, %rcx
    movq %r8, %rax
    mulq %rbp
    addq %rax, %r13
    adcq %rdx, %rsi
    adcq $0, %rcx
    movq %r9, %rax
    mulq %rbx
    addq %rax, %r13
    adcq %rdx, %rsi
    adcq $0, %rcx
    movq %r10, %rax
    mulq %r11
    addq %rax, %r13
    adcq %rdx, %rsi
    adcq $0, %rcx
    movq %r13, 40(%rdi)
    xorq %r13, %r13
    movq %r8, %rax
    mulq %r12
    addq %rax, %rsi
    adcq %rdx, %rcx
    adcq $0, %r13
    movq %r9, %rax
    mulq %rbp
    addq %rax, %rsi
    adcq %rdx, %rcx
    adcq $0, %r13
    movq %r10, %rax
    mulq %rbx
    addq %rax, %rsi
    adcq %rdx, %rcx
    adcq $0, %r13
    movq %rsi, 48(%rdi)
    xorq %rsi, %rsi
    movq %r8, %rax
    mulq %r14
    addq %rax, %rcx
    adcq %rdx, %r13
    adcq $0, %rsi
    movq %r9, %rax
    mulq %r12
    addq %rax, %rcx
    adcq %rdx, %r13
    adcq $0, %rsi
    movq %r10, %rax
    mulq %rbp
    addq %rax, %rcx
    adcq %rdx, %r13
    adcq $0, %rsi
    movq %r11, %rax
    mulq %rbx
    addq %rax, %rcx
    adcq %rdx, %r13
    adcq $0, %rsi
    movq %rcx, 56(%rdi)
    xorq %rcx, %rcx
    movq %r9, %rax
    mulq %r14
    addq %rax, %r13
    adcq %rdx, %rsi
    adcq $0, %rcx
    movq %r10, %rax
    mulq %r12
    addq %rax, %r13
    adcq %rdx, %rsi
    adcq $0, %rcx
    movq %r11, %rax
    mulq %rbp
    addq %rax, %r13
    adcq %rdx, %rsi
    adcq $0, %rcx
    movq %r13, 64(%rdi)
    xorq %r13, %r13
    movq %r10, %rax
    mulq %r14
    addq %rax, %rsi
    adcq %rdx, %rcx
    adcq $0, %r13
    movq %r11, %rax
    mulq %r12
    addq %rax, %rsi
    adcq %rdx, %rcx
    adcq $0, %r13
    movq %rbx, %rax
    mulq %rbp
    addq %rax, %rsi
    adcq %rdx, %rcx
    adcq $0, %r13
    movq %rsi, 72(%rdi)
    xorq %rsi, %rsi
    movq %r11, %rax
    mulq %r14
    addq %rax, %rcx
    adcq %rdx, %r13
    adcq $0, %rsi
    movq %rbx, %rax
    mulq %r12
    addq %rax, %rcx
    adcq %rdx, %r13
    adcq $0, %rsi
    movq %rcx, 80(%rdi)
    xorq %rcx, %rcx
    movq %rbx, %rax
    mulq %r14
    addq %rax, %r13
    adcq %rdx, %rsi
    adcq $0, %rcx
    movq %rbp, %rax
    mulq %r12
    addq %rax, %r13
    adcq %rdx, %rsi
    adcq $0, %rcx
    movq %r13, 88(%rdi)
    xorq %r13, %r13
    movq %rbp, %rax
    mulq %r14
    addq %rax, %rsi
    adcq %rdx, %rcx
    adcq $0, %r13
    movq %rsi, 96(%rdi)
    xorq %rsi, %rsi
    movq %r12, %rax
    mulq %r14
    addq %rax, %rcx
    adcq %rdx, %r13
    adcq $0, %rsi
    movq %rcx, 104(%rdi)
    xorq %rcx, %rcx
    movq %r13, 112(%rdi)
    movq $0, 120(%rdi)
    xorl %r13d, %r13d
    movq %r8, %rax
    mulq %rax
    movq 0(%rdi), %rsi
    movq 8(%rdi), %rcx
    xorl %r8d, %r8d
    addq %rsi, %rsi
    adcq %rcx, %rcx
    setc %r8b
    addq %r13, %rax
    adcq $0, %rdx
    addq %rsi, %rax
    adcq %rcx, %rdx
    adcq $0, %r8
    movq %rax, 0(%rdi)
    movq %rdx, 8(%rdi)
    movq %r8, %r13
    movq %r9, %rax
    mulq %rax
    movq 16(%rdi), %rsi
    movq 24(%rdi), %rcx
    xorl %r8d, %r8d
    addq %rsi, %rsi
    adcq %rcx, %rcx
    setc %r8b
    addq %r13, %rax
    adcq $0, %rdx
    addq %rsi, %rax
    adcq %rcx, %rdx
    adcq $0, %r8
    movq %rax, 16(%rdi)
    movq %rdx, 24(%rdi)
    movq %r8, %r13
    movq %r10, %rax
    mulq %rax
    movq 32(%rdi), %rsi
    movq 40(%rdi), %rcx
    xorl %r8d, %r8d
    addq %rsi, %rsi
    adcq %rcx, %rcx
    setc %r8b
    addq %r13, %rax
    adcq $0, %rdx
    addq %rsi, %rax
    adcq %rcx, %rdx
    adcq $0, %r8
    movq %rax, 32(%rdi)
    movq %rdx, 40(%rdi)
    movq %r8, %r13
    movq %r11, %rax
    mulq %rax
    movq 48(%rdi), %rsi
    movq 56(%rdi), %rcx
    xorl %r8d, %r8d
    addq %rsi, %rsi
    adcq %rcx, %rcx
    setc %r8b
    addq %r13, %rax
    adcq $0, %rdx
    addq %rsi, %rax
    adcq %rcx, %rdx
    adcq $0, %r8
    movq %rax, 48(%rdi)
    movq %rdx, 56(%rdi)
    movq %r8, %r13
    movq %rbx, %rax
    mulq %rax
    movq 64(%rdi), %rsi
    movq 72(%rdi), %rcx
    xorl %r8d, %r8d
    addq %rsi, %rsi
    adcq %rcx, %rcx
    setc %r8b
    addq %r13, %rax
    adcq $0, %rdx
    addq %rsi, %rax
    adcq %rcx, %rdx
    adcq $0, %r8
    movq %rax, 64(%rdi)
    movq %rdx, 72(%rdi)
    movq %r8, %r13
    movq %rbp, %rax
    mulq %rax
    movq 80(%rdi), %rsi
    movq 88(%rdi), %rcx
    xorl %r8d, %r8d
    addq %rsi, %rsi
    adcq %rcx, %rcx
    setc %r8b
    addq %r13, %rax
    adcq $0, %rdx
    addq %rsi, %rax
    adcq %rcx, %rdx
    adcq $0, %r8
    movq %rax, 80(%rdi)
    movq %rdx, 88(%rdi)
    movq %r8, %r13
    movq %r12, %rax
    mulq %rax
    movq 96(%rdi), %rsi
    movq 104(%rdi), %rcx
    xorl %r8d, %r8d
    addq %rsi, %rsi
    adcq %rcx, %rcx
    setc %r8b
    addq %r13, %rax
    adcq $0, %rdx
    addq %rsi, %rax
    adcq %rcx, %rdx
    adcq $0, %r8
    movq %rax, 96(%rdi)
    movq %rdx, 104(%rdi)
    movq %r8, %r13
    movq %r14, %rax
    mulq %rax
    movq 112(%rdi), %rsi
    movq 120(%rdi), %rcx
    xorl %r8d, %r8d
    addq %rsi, %rsi
    adcq %rcx, %rcx
    setc %r8b
    addq %r13, %rax
    adcq $0, %rdx
    addq %rsi, %rax
    adcq %rcx, %rdx
    adcq $0, %r8
    movq %rax, 112(%rdi)
    movq %rdx, 120(%rdi)
    movq %r8, %r13
    movq %rdx, %rax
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
.size .Lsquare_fixed_8, .-.Lsquare_fixed_8

.p2align 6
.type .Lsquare_fixed_9, @function
.Lsquare_fixed_9:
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
    movq 0(%rsi), %r8
    movq 8(%rsi), %r9
    movq 16(%rsi), %r10
    movq 24(%rsi), %r11
    movq 32(%rsi), %rbx
    movq 40(%rsi), %rbp
    movq 48(%rsi), %r12
    movq 56(%rsi), %r14
    movq 64(%rsi), %r15
    xorl %esi, %esi
    xorl %ecx, %ecx
    xorl %r13d, %r13d
    movq %rsi, 0(%rdi)
    xorq %rsi, %rsi
    movq %r8, %rax
    mulq %r9
    movq %rax, %rcx
    movq %rdx, %r13
    movq %rcx, 8(%rdi)
    xorq %rcx, %rcx
    movq %r8, %rax
    mulq %r10
    addq %rax, %r13
    adcq %rdx, %rsi
    adcq $0, %rcx
    movq %r13, 16(%rdi)
    xorq %r13, %r13
    movq %r8, %rax
    mulq %r11
    addq %rax, %rsi
    adcq %rdx, %rcx
    adcq $0, %r13
    movq %r9, %rax
    mulq %r10
    addq %rax, %rsi
    adcq %rdx, %rcx
    adcq $0, %r13
    movq %rsi, 24(%rdi)
    xorq %rsi, %rsi
    movq %r8, %rax
    mulq %rbx
    addq %rax, %rcx
    adcq %rdx, %r13
    adcq $0, %rsi
    movq %r9, %rax
    mulq %r11
    addq %rax, %rcx
    adcq %rdx, %r13
    adcq $0, %rsi
    movq %rcx, 32(%rdi)
    xorq %rcx, %rcx
    movq %r8, %rax
    mulq %rbp
    addq %rax, %r13
    adcq %rdx, %rsi
    adcq $0, %rcx
    movq %r9, %rax
    mulq %rbx
    addq %rax, %r13
    adcq %rdx, %rsi
    adcq $0, %rcx
    movq %r10, %rax
    mulq %r11
    addq %rax, %r13
    adcq %rdx, %rsi
    adcq $0, %rcx
    movq %r13, 40(%rdi)
    xorq %r13, %r13
    movq %r8, %rax
    mulq %r12
    addq %rax, %rsi
    adcq %rdx, %rcx
    adcq $0, %r13
    movq %r9, %rax
    mulq %rbp
    addq %rax, %rsi
    adcq %rdx, %rcx
    adcq $0, %r13
    movq %r10, %rax
    mulq %rbx
    addq %rax, %rsi
    adcq %rdx, %rcx
    adcq $0, %r13
    movq %rsi, 48(%rdi)
    xorq %rsi, %rsi
    movq %r8, %rax
    mulq %r14
    addq %rax, %rcx
    adcq %rdx, %r13
    adcq $0, %rsi
    movq %r9, %rax
    mulq %r12
    addq %rax, %rcx
    adcq %rdx, %r13
    adcq $0, %rsi
    movq %r10, %rax
    mulq %rbp
    addq %rax, %rcx
    adcq %rdx, %r13
    adcq $0, %rsi
    movq %r11, %rax
    mulq %rbx
    addq %rax, %rcx
    adcq %rdx, %r13
    adcq $0, %rsi
    movq %rcx, 56(%rdi)
    xorq %rcx, %rcx
    movq %r8, %rax
    mulq %r15
    addq %rax, %r13
    adcq %rdx, %rsi
    adcq $0, %rcx
    movq %r9, %rax
    mulq %r14
    addq %rax, %r13
    adcq %rdx, %rsi
    adcq $0, %rcx
    movq %r10, %rax
    mulq %r12
    addq %rax, %r13
    adcq %rdx, %rsi
    adcq $0, %rcx
    movq %r11, %rax
    mulq %rbp
    addq %rax, %r13
    adcq %rdx, %rsi
    adcq $0, %rcx
    movq %r13, 64(%rdi)
    xorq %r13, %r13
    movq %r9, %rax
    mulq %r15
    addq %rax, %rsi
    adcq %rdx, %rcx
    adcq $0, %r13
    movq %r10, %rax
    mulq %r14
    addq %rax, %rsi
    adcq %rdx, %rcx
    adcq $0, %r13
    movq %r11, %rax
    mulq %r12
    addq %rax, %rsi
    adcq %rdx, %rcx
    adcq $0, %r13
    movq %rbx, %rax
    mulq %rbp
    addq %rax, %rsi
    adcq %rdx, %rcx
    adcq $0, %r13
    movq %rsi, 72(%rdi)
    xorq %rsi, %rsi
    movq %r10, %rax
    mulq %r15
    addq %rax, %rcx
    adcq %rdx, %r13
    adcq $0, %rsi
    movq %r11, %rax
    mulq %r14
    addq %rax, %rcx
    adcq %rdx, %r13
    adcq $0, %rsi
    movq %rbx, %rax
    mulq %r12
    addq %rax, %rcx
    adcq %rdx, %r13
    adcq $0, %rsi
    movq %rcx, 80(%rdi)
    xorq %rcx, %rcx
    movq %r11, %rax
    mulq %r15
    addq %rax, %r13
    adcq %rdx, %rsi
    adcq $0, %rcx
    movq %rbx, %rax
    mulq %r14
    addq %rax, %r13
    adcq %rdx, %rsi
    adcq $0, %rcx
    movq %rbp, %rax
    mulq %r12
    addq %rax, %r13
    adcq %rdx, %rsi
    adcq $0, %rcx
    movq %r13, 88(%rdi)
    xorq %r13, %r13
    movq %rbx, %rax
    mulq %r15
    addq %rax, %rsi
    adcq %rdx, %rcx
    adcq $0, %r13
    movq %rbp, %rax
    mulq %r14
    addq %rax, %rsi
    adcq %rdx, %rcx
    adcq $0, %r13
    movq %rsi, 96(%rdi)
    xorq %rsi, %rsi
    movq %rbp, %rax
    mulq %r15
    addq %rax, %rcx
    adcq %rdx, %r13
    adcq $0, %rsi
    movq %r12, %rax
    mulq %r14
    addq %rax, %rcx
    adcq %rdx, %r13
    adcq $0, %rsi
    movq %rcx, 104(%rdi)
    xorq %rcx, %rcx
    movq %r12, %rax
    mulq %r15
    addq %rax, %r13
    adcq %rdx, %rsi
    adcq $0, %rcx
    movq %r13, 112(%rdi)
    xorq %r13, %r13
    movq %r14, %rax
    mulq %r15
    addq %rax, %rsi
    adcq %rdx, %rcx
    adcq $0, %r13
    movq %rsi, 120(%rdi)
    xorq %rsi, %rsi
    movq %rcx, 128(%rdi)
    movq $0, 136(%rdi)
    xorl %r13d, %r13d
    movq %r8, %rax
    mulq %rax
    movq 0(%rdi), %rsi
    movq 8(%rdi), %rcx
    xorl %r8d, %r8d
    addq %rsi, %rsi
    adcq %rcx, %rcx
    setc %r8b
    addq %r13, %rax
    adcq $0, %rdx
    addq %rsi, %rax
    adcq %rcx, %rdx
    adcq $0, %r8
    movq %rax, 0(%rdi)
    movq %rdx, 8(%rdi)
    movq %r8, %r13
    movq %r9, %rax
    mulq %rax
    movq 16(%rdi), %rsi
    movq 24(%rdi), %rcx
    xorl %r8d, %r8d
    addq %rsi, %rsi
    adcq %rcx, %rcx
    setc %r8b
    addq %r13, %rax
    adcq $0, %rdx
    addq %rsi, %rax
    adcq %rcx, %rdx
    adcq $0, %r8
    movq %rax, 16(%rdi)
    movq %rdx, 24(%rdi)
    movq %r8, %r13
    movq %r10, %rax
    mulq %rax
    movq 32(%rdi), %rsi
    movq 40(%rdi), %rcx
    xorl %r8d, %r8d
    addq %rsi, %rsi
    adcq %rcx, %rcx
    setc %r8b
    addq %r13, %rax
    adcq $0, %rdx
    addq %rsi, %rax
    adcq %rcx, %rdx
    adcq $0, %r8
    movq %rax, 32(%rdi)
    movq %rdx, 40(%rdi)
    movq %r8, %r13
    movq %r11, %rax
    mulq %rax
    movq 48(%rdi), %rsi
    movq 56(%rdi), %rcx
    xorl %r8d, %r8d
    addq %rsi, %rsi
    adcq %rcx, %rcx
    setc %r8b
    addq %r13, %rax
    adcq $0, %rdx
    addq %rsi, %rax
    adcq %rcx, %rdx
    adcq $0, %r8
    movq %rax, 48(%rdi)
    movq %rdx, 56(%rdi)
    movq %r8, %r13
    movq %rbx, %rax
    mulq %rax
    movq 64(%rdi), %rsi
    movq 72(%rdi), %rcx
    xorl %r8d, %r8d
    addq %rsi, %rsi
    adcq %rcx, %rcx
    setc %r8b
    addq %r13, %rax
    adcq $0, %rdx
    addq %rsi, %rax
    adcq %rcx, %rdx
    adcq $0, %r8
    movq %rax, 64(%rdi)
    movq %rdx, 72(%rdi)
    movq %r8, %r13
    movq %rbp, %rax
    mulq %rax
    movq 80(%rdi), %rsi
    movq 88(%rdi), %rcx
    xorl %r8d, %r8d
    addq %rsi, %rsi
    adcq %rcx, %rcx
    setc %r8b
    addq %r13, %rax
    adcq $0, %rdx
    addq %rsi, %rax
    adcq %rcx, %rdx
    adcq $0, %r8
    movq %rax, 80(%rdi)
    movq %rdx, 88(%rdi)
    movq %r8, %r13
    movq %r12, %rax
    mulq %rax
    movq 96(%rdi), %rsi
    movq 104(%rdi), %rcx
    xorl %r8d, %r8d
    addq %rsi, %rsi
    adcq %rcx, %rcx
    setc %r8b
    addq %r13, %rax
    adcq $0, %rdx
    addq %rsi, %rax
    adcq %rcx, %rdx
    adcq $0, %r8
    movq %rax, 96(%rdi)
    movq %rdx, 104(%rdi)
    movq %r8, %r13
    movq %r14, %rax
    mulq %rax
    movq 112(%rdi), %rsi
    movq 120(%rdi), %rcx
    xorl %r8d, %r8d
    addq %rsi, %rsi
    adcq %rcx, %rcx
    setc %r8b
    addq %r13, %rax
    adcq $0, %rdx
    addq %rsi, %rax
    adcq %rcx, %rdx
    adcq $0, %r8
    movq %rax, 112(%rdi)
    movq %rdx, 120(%rdi)
    movq %r8, %r13
    movq %r15, %rax
    mulq %rax
    movq 128(%rdi), %rsi
    movq 136(%rdi), %rcx
    xorl %r8d, %r8d
    addq %rsi, %rsi
    adcq %rcx, %rcx
    setc %r8b
    addq %r13, %rax
    adcq $0, %rdx
    addq %rsi, %rax
    adcq %rcx, %rdx
    adcq $0, %r8
    movq %rax, 128(%rdi)
    movq %rdx, 136(%rdi)
    movq %r8, %r13
    movq %rdx, %rax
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
    .cfi_endproc
.size .Lsquare_fixed_9, .-.Lsquare_fixed_9

.section .rodata
.p2align 2
.Lsquare_fixed_table:
    .long .Lsquare_fixed_2 - .Lsquare_fixed_table
    .long .Lsquare_fixed_3 - .Lsquare_fixed_table
    .long numz_words_square_four - .Lsquare_fixed_table
    .long .Lsquare_fixed_5 - .Lsquare_fixed_table
    .long .Lsquare_fixed_6 - .Lsquare_fixed_table
    .long .Lsquare_fixed_7 - .Lsquare_fixed_table
    .long .Lsquare_fixed_8 - .Lsquare_fixed_table
    .long .Lsquare_fixed_9 - .Lsquare_fixed_table
    .long .Lsquare_fixed_10 - .Lsquare_fixed_table
    .long .Lsquare_fixed_11 - .Lsquare_fixed_table
    .long .Lsquare_fixed_12 - .Lsquare_fixed_table
    .long .Lsquare_fixed_13 - .Lsquare_fixed_table
    .long .Lsquare_fixed_14 - .Lsquare_fixed_table
    .long .Lsquare_fixed_15 - .Lsquare_fixed_table
    .long .Lsquare_fixed_16 - .Lsquare_fixed_table
    .long .Lsquare_fixed_17 - .Lsquare_fixed_table
    .long .Lsquare_fixed_18 - .Lsquare_fixed_table
    .long .Lsquare_fixed_19 - .Lsquare_fixed_table
.text

/* Medium base squares keep their disjoint input borrowed in memory. Explicit
 * undoubled off-diagonal columns eliminate row control and carry copies; the
 * final two-word columns fuse doubling with diagonal products. All registers
 * are caller-saved, and every count10..17 is represented in dense dispatch. */
.p2align 6
.type .Lsquare_fixed_10, @function
.Lsquare_fixed_10:
    .cfi_startproc
    endbr64
    xorl %ecx, %ecx
    xorl %r8d, %r8d
    xorl %r9d, %r9d
    xorl %r10d, %r10d
    movq (%rsi), %rax
    mulq %rax
    movq %rax, (%rdi)
    movq %rdx, %r11
    /* Output column 1: accumulate each off-diagonal product once. */
    movq 0(%rsi), %rax
    mulq 8(%rsi)
    movq %rax, %r8
    movq %rdx, %r9
    addq %r8, %r8
    adcq $0, %r10
    addq %r11, %r8
    adcq $0, %r10
    movq %r10, %r11
    xorl %r10d, %r10d
    movq %r8, 8(%rdi)
    xorq %r8, %r8
    /* Output column 2: accumulate each off-diagonal product once. */
    movq 0(%rsi), %rax
    mulq 16(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    addq %r9, %r9
    adcq $0, %r10
    addq %r11, %r9
    adcq $0, %r10
    movq 8(%rsi), %rax
    mulq %rax
    addq %rax, %r9
    adcq %rdx, %r10
    movq %r10, %r11
    movq $0, %r10
    adcq $0, %r10
    movq %r9, 16(%rdi)
    xorq %r9, %r9
    /* Output column 3: accumulate each off-diagonal product once. */
    movq 0(%rsi), %rax
    mulq 24(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 8(%rsi), %rax
    mulq 16(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    addq %rcx, %rcx
    adcq $0, %r10
    addq %r11, %rcx
    adcq $0, %r10
    movq %r10, %r11
    xorl %r10d, %r10d
    movq %rcx, 24(%rdi)
    xorq %rcx, %rcx
    /* Output column 4: accumulate each off-diagonal product once. */
    movq 0(%rsi), %rax
    mulq 32(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 8(%rsi), %rax
    mulq 24(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    addq %r8, %r8
    adcq $0, %r10
    addq %r11, %r8
    adcq $0, %r10
    movq 16(%rsi), %rax
    mulq %rax
    addq %rax, %r8
    adcq %rdx, %r10
    movq %r10, %r11
    movq $0, %r10
    adcq $0, %r10
    movq %r8, 32(%rdi)
    xorq %r8, %r8
    /* Output column 5: accumulate each off-diagonal product once. */
    movq 0(%rsi), %rax
    mulq 40(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 8(%rsi), %rax
    mulq 32(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 16(%rsi), %rax
    mulq 24(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    addq %r9, %r9
    adcq $0, %r10
    addq %r11, %r9
    adcq $0, %r10
    movq %r10, %r11
    xorl %r10d, %r10d
    movq %r9, 40(%rdi)
    xorq %r9, %r9
    /* Output column 6: accumulate each off-diagonal product once. */
    movq 0(%rsi), %rax
    mulq 48(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 8(%rsi), %rax
    mulq 40(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 16(%rsi), %rax
    mulq 32(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    addq %rcx, %rcx
    adcq $0, %r10
    addq %r11, %rcx
    adcq $0, %r10
    movq 24(%rsi), %rax
    mulq %rax
    addq %rax, %rcx
    adcq %rdx, %r10
    movq %r10, %r11
    movq $0, %r10
    adcq $0, %r10
    movq %rcx, 48(%rdi)
    xorq %rcx, %rcx
    /* Output column 7: accumulate each off-diagonal product once. */
    movq 0(%rsi), %rax
    mulq 56(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 8(%rsi), %rax
    mulq 48(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 16(%rsi), %rax
    mulq 40(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 24(%rsi), %rax
    mulq 32(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    addq %r8, %r8
    adcq $0, %r10
    addq %r11, %r8
    adcq $0, %r10
    movq %r10, %r11
    xorl %r10d, %r10d
    movq %r8, 56(%rdi)
    xorq %r8, %r8
    /* Output column 8: accumulate each off-diagonal product once. */
    movq 0(%rsi), %rax
    mulq 64(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 8(%rsi), %rax
    mulq 56(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 16(%rsi), %rax
    mulq 48(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 24(%rsi), %rax
    mulq 40(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    addq %r9, %r9
    adcq $0, %r10
    addq %r11, %r9
    adcq $0, %r10
    movq 32(%rsi), %rax
    mulq %rax
    addq %rax, %r9
    adcq %rdx, %r10
    movq %r10, %r11
    movq $0, %r10
    adcq $0, %r10
    movq %r9, 64(%rdi)
    xorq %r9, %r9
    /* Output column 9: accumulate each off-diagonal product once. */
    movq 0(%rsi), %rax
    mulq 72(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 8(%rsi), %rax
    mulq 64(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 16(%rsi), %rax
    mulq 56(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 24(%rsi), %rax
    mulq 48(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 32(%rsi), %rax
    mulq 40(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    addq %rcx, %rcx
    adcq $0, %r10
    addq %r11, %rcx
    adcq $0, %r10
    movq %r10, %r11
    xorl %r10d, %r10d
    movq %rcx, 72(%rdi)
    xorq %rcx, %rcx
    /* Output column 10: accumulate each off-diagonal product once. */
    movq 8(%rsi), %rax
    mulq 72(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 16(%rsi), %rax
    mulq 64(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 24(%rsi), %rax
    mulq 56(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 32(%rsi), %rax
    mulq 48(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    addq %r8, %r8
    adcq $0, %r10
    addq %r11, %r8
    adcq $0, %r10
    movq 40(%rsi), %rax
    mulq %rax
    addq %rax, %r8
    adcq %rdx, %r10
    movq %r10, %r11
    movq $0, %r10
    adcq $0, %r10
    movq %r8, 80(%rdi)
    xorq %r8, %r8
    /* Output column 11: accumulate each off-diagonal product once. */
    movq 16(%rsi), %rax
    mulq 72(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 24(%rsi), %rax
    mulq 64(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 32(%rsi), %rax
    mulq 56(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 40(%rsi), %rax
    mulq 48(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    addq %r9, %r9
    adcq $0, %r10
    addq %r11, %r9
    adcq $0, %r10
    movq %r10, %r11
    xorl %r10d, %r10d
    movq %r9, 88(%rdi)
    xorq %r9, %r9
    /* Output column 12: accumulate each off-diagonal product once. */
    movq 24(%rsi), %rax
    mulq 72(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 32(%rsi), %rax
    mulq 64(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 40(%rsi), %rax
    mulq 56(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    addq %rcx, %rcx
    adcq $0, %r10
    addq %r11, %rcx
    adcq $0, %r10
    movq 48(%rsi), %rax
    mulq %rax
    addq %rax, %rcx
    adcq %rdx, %r10
    movq %r10, %r11
    movq $0, %r10
    adcq $0, %r10
    movq %rcx, 96(%rdi)
    xorq %rcx, %rcx
    /* Output column 13: accumulate each off-diagonal product once. */
    movq 32(%rsi), %rax
    mulq 72(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 40(%rsi), %rax
    mulq 64(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 48(%rsi), %rax
    mulq 56(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    addq %r8, %r8
    adcq $0, %r10
    addq %r11, %r8
    adcq $0, %r10
    movq %r10, %r11
    xorl %r10d, %r10d
    movq %r8, 104(%rdi)
    xorq %r8, %r8
    /* Output column 14: accumulate each off-diagonal product once. */
    movq 40(%rsi), %rax
    mulq 72(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 48(%rsi), %rax
    mulq 64(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    addq %r9, %r9
    adcq $0, %r10
    addq %r11, %r9
    adcq $0, %r10
    movq 56(%rsi), %rax
    mulq %rax
    addq %rax, %r9
    adcq %rdx, %r10
    movq %r10, %r11
    movq $0, %r10
    adcq $0, %r10
    movq %r9, 112(%rdi)
    xorq %r9, %r9
    /* Output column 15: accumulate each off-diagonal product once. */
    movq 48(%rsi), %rax
    mulq 72(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 56(%rsi), %rax
    mulq 64(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    addq %rcx, %rcx
    adcq $0, %r10
    addq %r11, %rcx
    adcq $0, %r10
    movq %r10, %r11
    xorl %r10d, %r10d
    movq %rcx, 120(%rdi)
    xorq %rcx, %rcx
    /* Output column 16: accumulate each off-diagonal product once. */
    movq 56(%rsi), %rax
    mulq 72(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    addq %r8, %r8
    adcq $0, %r10
    addq %r11, %r8
    adcq $0, %r10
    movq 64(%rsi), %rax
    mulq %rax
    addq %rax, %r8
    adcq %rdx, %r10
    movq %r10, %r11
    movq $0, %r10
    adcq $0, %r10
    movq %r8, 128(%rdi)
    xorq %r8, %r8
    /* Output column 17: accumulate each off-diagonal product once. */
    movq 64(%rsi), %rax
    mulq 72(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    addq %r9, %r9
    adcq $0, %r10
    addq %r11, %r9
    adcq $0, %r10
    movq %r10, %r11
    xorl %r10d, %r10d
    movq %r9, 136(%rdi)
    xorq %r9, %r9
    /* Output column 18: accumulate each off-diagonal product once. */
    addq %rcx, %rcx
    adcq $0, %r10
    addq %r11, %rcx
    adcq $0, %r10
    movq 72(%rsi), %rax
    mulq %rax
    addq %rax, %rcx
    adcq %rdx, %r10
    movq %r10, %r11
    movq $0, %r10
    adcq $0, %r10
    movq %rcx, 144(%rdi)
    movq %r11, 152(%rdi)
    movq %r11, %rax
    ret
    .cfi_endproc
.size .Lsquare_fixed_10, .-.Lsquare_fixed_10

.p2align 6
.type .Lsquare_fixed_11, @function
.Lsquare_fixed_11:
    .cfi_startproc
    endbr64
    xorl %ecx, %ecx
    xorl %r8d, %r8d
    xorl %r9d, %r9d
    xorl %r10d, %r10d
    movq (%rsi), %rax
    mulq %rax
    movq %rax, (%rdi)
    movq %rdx, %r11
    /* Output column 1: accumulate each off-diagonal product once. */
    movq 0(%rsi), %rax
    mulq 8(%rsi)
    movq %rax, %r8
    movq %rdx, %r9
    addq %r8, %r8
    adcq $0, %r10
    addq %r11, %r8
    adcq $0, %r10
    movq %r10, %r11
    xorl %r10d, %r10d
    movq %r8, 8(%rdi)
    xorq %r8, %r8
    /* Output column 2: accumulate each off-diagonal product once. */
    movq 0(%rsi), %rax
    mulq 16(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    addq %r9, %r9
    adcq $0, %r10
    addq %r11, %r9
    adcq $0, %r10
    movq 8(%rsi), %rax
    mulq %rax
    addq %rax, %r9
    adcq %rdx, %r10
    movq %r10, %r11
    movq $0, %r10
    adcq $0, %r10
    movq %r9, 16(%rdi)
    xorq %r9, %r9
    /* Output column 3: accumulate each off-diagonal product once. */
    movq 0(%rsi), %rax
    mulq 24(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 8(%rsi), %rax
    mulq 16(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    addq %rcx, %rcx
    adcq $0, %r10
    addq %r11, %rcx
    adcq $0, %r10
    movq %r10, %r11
    xorl %r10d, %r10d
    movq %rcx, 24(%rdi)
    xorq %rcx, %rcx
    /* Output column 4: accumulate each off-diagonal product once. */
    movq 0(%rsi), %rax
    mulq 32(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 8(%rsi), %rax
    mulq 24(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    addq %r8, %r8
    adcq $0, %r10
    addq %r11, %r8
    adcq $0, %r10
    movq 16(%rsi), %rax
    mulq %rax
    addq %rax, %r8
    adcq %rdx, %r10
    movq %r10, %r11
    movq $0, %r10
    adcq $0, %r10
    movq %r8, 32(%rdi)
    xorq %r8, %r8
    /* Output column 5: accumulate each off-diagonal product once. */
    movq 0(%rsi), %rax
    mulq 40(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 8(%rsi), %rax
    mulq 32(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 16(%rsi), %rax
    mulq 24(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    addq %r9, %r9
    adcq $0, %r10
    addq %r11, %r9
    adcq $0, %r10
    movq %r10, %r11
    xorl %r10d, %r10d
    movq %r9, 40(%rdi)
    xorq %r9, %r9
    /* Output column 6: accumulate each off-diagonal product once. */
    movq 0(%rsi), %rax
    mulq 48(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 8(%rsi), %rax
    mulq 40(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 16(%rsi), %rax
    mulq 32(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    addq %rcx, %rcx
    adcq $0, %r10
    addq %r11, %rcx
    adcq $0, %r10
    movq 24(%rsi), %rax
    mulq %rax
    addq %rax, %rcx
    adcq %rdx, %r10
    movq %r10, %r11
    movq $0, %r10
    adcq $0, %r10
    movq %rcx, 48(%rdi)
    xorq %rcx, %rcx
    /* Output column 7: accumulate each off-diagonal product once. */
    movq 0(%rsi), %rax
    mulq 56(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 8(%rsi), %rax
    mulq 48(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 16(%rsi), %rax
    mulq 40(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 24(%rsi), %rax
    mulq 32(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    addq %r8, %r8
    adcq $0, %r10
    addq %r11, %r8
    adcq $0, %r10
    movq %r10, %r11
    xorl %r10d, %r10d
    movq %r8, 56(%rdi)
    xorq %r8, %r8
    /* Output column 8: accumulate each off-diagonal product once. */
    movq 0(%rsi), %rax
    mulq 64(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 8(%rsi), %rax
    mulq 56(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 16(%rsi), %rax
    mulq 48(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 24(%rsi), %rax
    mulq 40(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    addq %r9, %r9
    adcq $0, %r10
    addq %r11, %r9
    adcq $0, %r10
    movq 32(%rsi), %rax
    mulq %rax
    addq %rax, %r9
    adcq %rdx, %r10
    movq %r10, %r11
    movq $0, %r10
    adcq $0, %r10
    movq %r9, 64(%rdi)
    xorq %r9, %r9
    /* Output column 9: accumulate each off-diagonal product once. */
    movq 0(%rsi), %rax
    mulq 72(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 8(%rsi), %rax
    mulq 64(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 16(%rsi), %rax
    mulq 56(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 24(%rsi), %rax
    mulq 48(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 32(%rsi), %rax
    mulq 40(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    addq %rcx, %rcx
    adcq $0, %r10
    addq %r11, %rcx
    adcq $0, %r10
    movq %r10, %r11
    xorl %r10d, %r10d
    movq %rcx, 72(%rdi)
    xorq %rcx, %rcx
    /* Output column 10: accumulate each off-diagonal product once. */
    movq 0(%rsi), %rax
    mulq 80(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 8(%rsi), %rax
    mulq 72(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 16(%rsi), %rax
    mulq 64(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 24(%rsi), %rax
    mulq 56(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 32(%rsi), %rax
    mulq 48(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    addq %r8, %r8
    adcq $0, %r10
    addq %r11, %r8
    adcq $0, %r10
    movq 40(%rsi), %rax
    mulq %rax
    addq %rax, %r8
    adcq %rdx, %r10
    movq %r10, %r11
    movq $0, %r10
    adcq $0, %r10
    movq %r8, 80(%rdi)
    xorq %r8, %r8
    /* Output column 11: accumulate each off-diagonal product once. */
    movq 8(%rsi), %rax
    mulq 80(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 16(%rsi), %rax
    mulq 72(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 24(%rsi), %rax
    mulq 64(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 32(%rsi), %rax
    mulq 56(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 40(%rsi), %rax
    mulq 48(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    addq %r9, %r9
    adcq $0, %r10
    addq %r11, %r9
    adcq $0, %r10
    movq %r10, %r11
    xorl %r10d, %r10d
    movq %r9, 88(%rdi)
    xorq %r9, %r9
    /* Output column 12: accumulate each off-diagonal product once. */
    movq 16(%rsi), %rax
    mulq 80(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 24(%rsi), %rax
    mulq 72(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 32(%rsi), %rax
    mulq 64(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 40(%rsi), %rax
    mulq 56(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    addq %rcx, %rcx
    adcq $0, %r10
    addq %r11, %rcx
    adcq $0, %r10
    movq 48(%rsi), %rax
    mulq %rax
    addq %rax, %rcx
    adcq %rdx, %r10
    movq %r10, %r11
    movq $0, %r10
    adcq $0, %r10
    movq %rcx, 96(%rdi)
    xorq %rcx, %rcx
    /* Output column 13: accumulate each off-diagonal product once. */
    movq 24(%rsi), %rax
    mulq 80(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 32(%rsi), %rax
    mulq 72(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 40(%rsi), %rax
    mulq 64(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 48(%rsi), %rax
    mulq 56(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    addq %r8, %r8
    adcq $0, %r10
    addq %r11, %r8
    adcq $0, %r10
    movq %r10, %r11
    xorl %r10d, %r10d
    movq %r8, 104(%rdi)
    xorq %r8, %r8
    /* Output column 14: accumulate each off-diagonal product once. */
    movq 32(%rsi), %rax
    mulq 80(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 40(%rsi), %rax
    mulq 72(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 48(%rsi), %rax
    mulq 64(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    addq %r9, %r9
    adcq $0, %r10
    addq %r11, %r9
    adcq $0, %r10
    movq 56(%rsi), %rax
    mulq %rax
    addq %rax, %r9
    adcq %rdx, %r10
    movq %r10, %r11
    movq $0, %r10
    adcq $0, %r10
    movq %r9, 112(%rdi)
    xorq %r9, %r9
    /* Output column 15: accumulate each off-diagonal product once. */
    movq 40(%rsi), %rax
    mulq 80(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 48(%rsi), %rax
    mulq 72(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 56(%rsi), %rax
    mulq 64(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    addq %rcx, %rcx
    adcq $0, %r10
    addq %r11, %rcx
    adcq $0, %r10
    movq %r10, %r11
    xorl %r10d, %r10d
    movq %rcx, 120(%rdi)
    xorq %rcx, %rcx
    /* Output column 16: accumulate each off-diagonal product once. */
    movq 48(%rsi), %rax
    mulq 80(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 56(%rsi), %rax
    mulq 72(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    addq %r8, %r8
    adcq $0, %r10
    addq %r11, %r8
    adcq $0, %r10
    movq 64(%rsi), %rax
    mulq %rax
    addq %rax, %r8
    adcq %rdx, %r10
    movq %r10, %r11
    movq $0, %r10
    adcq $0, %r10
    movq %r8, 128(%rdi)
    xorq %r8, %r8
    /* Output column 17: accumulate each off-diagonal product once. */
    movq 56(%rsi), %rax
    mulq 80(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 64(%rsi), %rax
    mulq 72(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    addq %r9, %r9
    adcq $0, %r10
    addq %r11, %r9
    adcq $0, %r10
    movq %r10, %r11
    xorl %r10d, %r10d
    movq %r9, 136(%rdi)
    xorq %r9, %r9
    /* Output column 18: accumulate each off-diagonal product once. */
    movq 64(%rsi), %rax
    mulq 80(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    addq %rcx, %rcx
    adcq $0, %r10
    addq %r11, %rcx
    adcq $0, %r10
    movq 72(%rsi), %rax
    mulq %rax
    addq %rax, %rcx
    adcq %rdx, %r10
    movq %r10, %r11
    movq $0, %r10
    adcq $0, %r10
    movq %rcx, 144(%rdi)
    xorq %rcx, %rcx
    /* Output column 19: accumulate each off-diagonal product once. */
    movq 72(%rsi), %rax
    mulq 80(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    addq %r8, %r8
    adcq $0, %r10
    addq %r11, %r8
    adcq $0, %r10
    movq %r10, %r11
    xorl %r10d, %r10d
    movq %r8, 152(%rdi)
    xorq %r8, %r8
    /* Output column 20: accumulate each off-diagonal product once. */
    addq %r9, %r9
    adcq $0, %r10
    addq %r11, %r9
    adcq $0, %r10
    movq 80(%rsi), %rax
    mulq %rax
    addq %rax, %r9
    adcq %rdx, %r10
    movq %r10, %r11
    movq $0, %r10
    adcq $0, %r10
    movq %r9, 160(%rdi)
    movq %r11, 168(%rdi)
    movq %r11, %rax
    ret
    .cfi_endproc
.size .Lsquare_fixed_11, .-.Lsquare_fixed_11

.p2align 6
.type .Lsquare_fixed_12, @function
.Lsquare_fixed_12:
    .cfi_startproc
    endbr64
    xorl %ecx, %ecx
    xorl %r8d, %r8d
    xorl %r9d, %r9d
    xorl %r10d, %r10d
    movq (%rsi), %rax
    mulq %rax
    movq %rax, (%rdi)
    movq %rdx, %r11
    /* Output column 1: accumulate each off-diagonal product once. */
    movq 0(%rsi), %rax
    mulq 8(%rsi)
    movq %rax, %r8
    movq %rdx, %r9
    addq %r8, %r8
    adcq $0, %r10
    addq %r11, %r8
    adcq $0, %r10
    movq %r10, %r11
    xorl %r10d, %r10d
    movq %r8, 8(%rdi)
    xorq %r8, %r8
    /* Output column 2: accumulate each off-diagonal product once. */
    movq 0(%rsi), %rax
    mulq 16(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    addq %r9, %r9
    adcq $0, %r10
    addq %r11, %r9
    adcq $0, %r10
    movq 8(%rsi), %rax
    mulq %rax
    addq %rax, %r9
    adcq %rdx, %r10
    movq %r10, %r11
    movq $0, %r10
    adcq $0, %r10
    movq %r9, 16(%rdi)
    xorq %r9, %r9
    /* Output column 3: accumulate each off-diagonal product once. */
    movq 0(%rsi), %rax
    mulq 24(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 8(%rsi), %rax
    mulq 16(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    addq %rcx, %rcx
    adcq $0, %r10
    addq %r11, %rcx
    adcq $0, %r10
    movq %r10, %r11
    xorl %r10d, %r10d
    movq %rcx, 24(%rdi)
    xorq %rcx, %rcx
    /* Output column 4: accumulate each off-diagonal product once. */
    movq 0(%rsi), %rax
    mulq 32(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 8(%rsi), %rax
    mulq 24(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    addq %r8, %r8
    adcq $0, %r10
    addq %r11, %r8
    adcq $0, %r10
    movq 16(%rsi), %rax
    mulq %rax
    addq %rax, %r8
    adcq %rdx, %r10
    movq %r10, %r11
    movq $0, %r10
    adcq $0, %r10
    movq %r8, 32(%rdi)
    xorq %r8, %r8
    /* Output column 5: accumulate each off-diagonal product once. */
    movq 0(%rsi), %rax
    mulq 40(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 8(%rsi), %rax
    mulq 32(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 16(%rsi), %rax
    mulq 24(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    addq %r9, %r9
    adcq $0, %r10
    addq %r11, %r9
    adcq $0, %r10
    movq %r10, %r11
    xorl %r10d, %r10d
    movq %r9, 40(%rdi)
    xorq %r9, %r9
    /* Output column 6: accumulate each off-diagonal product once. */
    movq 0(%rsi), %rax
    mulq 48(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 8(%rsi), %rax
    mulq 40(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 16(%rsi), %rax
    mulq 32(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    addq %rcx, %rcx
    adcq $0, %r10
    addq %r11, %rcx
    adcq $0, %r10
    movq 24(%rsi), %rax
    mulq %rax
    addq %rax, %rcx
    adcq %rdx, %r10
    movq %r10, %r11
    movq $0, %r10
    adcq $0, %r10
    movq %rcx, 48(%rdi)
    xorq %rcx, %rcx
    /* Output column 7: accumulate each off-diagonal product once. */
    movq 0(%rsi), %rax
    mulq 56(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 8(%rsi), %rax
    mulq 48(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 16(%rsi), %rax
    mulq 40(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 24(%rsi), %rax
    mulq 32(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    addq %r8, %r8
    adcq $0, %r10
    addq %r11, %r8
    adcq $0, %r10
    movq %r10, %r11
    xorl %r10d, %r10d
    movq %r8, 56(%rdi)
    xorq %r8, %r8
    /* Output column 8: accumulate each off-diagonal product once. */
    movq 0(%rsi), %rax
    mulq 64(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 8(%rsi), %rax
    mulq 56(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 16(%rsi), %rax
    mulq 48(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 24(%rsi), %rax
    mulq 40(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    addq %r9, %r9
    adcq $0, %r10
    addq %r11, %r9
    adcq $0, %r10
    movq 32(%rsi), %rax
    mulq %rax
    addq %rax, %r9
    adcq %rdx, %r10
    movq %r10, %r11
    movq $0, %r10
    adcq $0, %r10
    movq %r9, 64(%rdi)
    xorq %r9, %r9
    /* Output column 9: accumulate each off-diagonal product once. */
    movq 0(%rsi), %rax
    mulq 72(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 8(%rsi), %rax
    mulq 64(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 16(%rsi), %rax
    mulq 56(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 24(%rsi), %rax
    mulq 48(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 32(%rsi), %rax
    mulq 40(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    addq %rcx, %rcx
    adcq $0, %r10
    addq %r11, %rcx
    adcq $0, %r10
    movq %r10, %r11
    xorl %r10d, %r10d
    movq %rcx, 72(%rdi)
    xorq %rcx, %rcx
    /* Output column 10: accumulate each off-diagonal product once. */
    movq 0(%rsi), %rax
    mulq 80(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 8(%rsi), %rax
    mulq 72(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 16(%rsi), %rax
    mulq 64(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 24(%rsi), %rax
    mulq 56(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 32(%rsi), %rax
    mulq 48(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    addq %r8, %r8
    adcq $0, %r10
    addq %r11, %r8
    adcq $0, %r10
    movq 40(%rsi), %rax
    mulq %rax
    addq %rax, %r8
    adcq %rdx, %r10
    movq %r10, %r11
    movq $0, %r10
    adcq $0, %r10
    movq %r8, 80(%rdi)
    xorq %r8, %r8
    /* Output column 11: accumulate each off-diagonal product once. */
    movq 0(%rsi), %rax
    mulq 88(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 8(%rsi), %rax
    mulq 80(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 16(%rsi), %rax
    mulq 72(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 24(%rsi), %rax
    mulq 64(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 32(%rsi), %rax
    mulq 56(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 40(%rsi), %rax
    mulq 48(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    addq %r9, %r9
    adcq $0, %r10
    addq %r11, %r9
    adcq $0, %r10
    movq %r10, %r11
    xorl %r10d, %r10d
    movq %r9, 88(%rdi)
    xorq %r9, %r9
    /* Output column 12: accumulate each off-diagonal product once. */
    movq 8(%rsi), %rax
    mulq 88(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 16(%rsi), %rax
    mulq 80(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 24(%rsi), %rax
    mulq 72(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 32(%rsi), %rax
    mulq 64(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 40(%rsi), %rax
    mulq 56(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    addq %rcx, %rcx
    adcq $0, %r10
    addq %r11, %rcx
    adcq $0, %r10
    movq 48(%rsi), %rax
    mulq %rax
    addq %rax, %rcx
    adcq %rdx, %r10
    movq %r10, %r11
    movq $0, %r10
    adcq $0, %r10
    movq %rcx, 96(%rdi)
    xorq %rcx, %rcx
    /* Output column 13: accumulate each off-diagonal product once. */
    movq 16(%rsi), %rax
    mulq 88(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 24(%rsi), %rax
    mulq 80(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 32(%rsi), %rax
    mulq 72(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 40(%rsi), %rax
    mulq 64(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 48(%rsi), %rax
    mulq 56(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    addq %r8, %r8
    adcq $0, %r10
    addq %r11, %r8
    adcq $0, %r10
    movq %r10, %r11
    xorl %r10d, %r10d
    movq %r8, 104(%rdi)
    xorq %r8, %r8
    /* Output column 14: accumulate each off-diagonal product once. */
    movq 24(%rsi), %rax
    mulq 88(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 32(%rsi), %rax
    mulq 80(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 40(%rsi), %rax
    mulq 72(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 48(%rsi), %rax
    mulq 64(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    addq %r9, %r9
    adcq $0, %r10
    addq %r11, %r9
    adcq $0, %r10
    movq 56(%rsi), %rax
    mulq %rax
    addq %rax, %r9
    adcq %rdx, %r10
    movq %r10, %r11
    movq $0, %r10
    adcq $0, %r10
    movq %r9, 112(%rdi)
    xorq %r9, %r9
    /* Output column 15: accumulate each off-diagonal product once. */
    movq 32(%rsi), %rax
    mulq 88(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 40(%rsi), %rax
    mulq 80(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 48(%rsi), %rax
    mulq 72(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 56(%rsi), %rax
    mulq 64(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    addq %rcx, %rcx
    adcq $0, %r10
    addq %r11, %rcx
    adcq $0, %r10
    movq %r10, %r11
    xorl %r10d, %r10d
    movq %rcx, 120(%rdi)
    xorq %rcx, %rcx
    /* Output column 16: accumulate each off-diagonal product once. */
    movq 40(%rsi), %rax
    mulq 88(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 48(%rsi), %rax
    mulq 80(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 56(%rsi), %rax
    mulq 72(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    addq %r8, %r8
    adcq $0, %r10
    addq %r11, %r8
    adcq $0, %r10
    movq 64(%rsi), %rax
    mulq %rax
    addq %rax, %r8
    adcq %rdx, %r10
    movq %r10, %r11
    movq $0, %r10
    adcq $0, %r10
    movq %r8, 128(%rdi)
    xorq %r8, %r8
    /* Output column 17: accumulate each off-diagonal product once. */
    movq 48(%rsi), %rax
    mulq 88(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 56(%rsi), %rax
    mulq 80(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 64(%rsi), %rax
    mulq 72(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    addq %r9, %r9
    adcq $0, %r10
    addq %r11, %r9
    adcq $0, %r10
    movq %r10, %r11
    xorl %r10d, %r10d
    movq %r9, 136(%rdi)
    xorq %r9, %r9
    /* Output column 18: accumulate each off-diagonal product once. */
    movq 56(%rsi), %rax
    mulq 88(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 64(%rsi), %rax
    mulq 80(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    addq %rcx, %rcx
    adcq $0, %r10
    addq %r11, %rcx
    adcq $0, %r10
    movq 72(%rsi), %rax
    mulq %rax
    addq %rax, %rcx
    adcq %rdx, %r10
    movq %r10, %r11
    movq $0, %r10
    adcq $0, %r10
    movq %rcx, 144(%rdi)
    xorq %rcx, %rcx
    /* Output column 19: accumulate each off-diagonal product once. */
    movq 64(%rsi), %rax
    mulq 88(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 72(%rsi), %rax
    mulq 80(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    addq %r8, %r8
    adcq $0, %r10
    addq %r11, %r8
    adcq $0, %r10
    movq %r10, %r11
    xorl %r10d, %r10d
    movq %r8, 152(%rdi)
    xorq %r8, %r8
    /* Output column 20: accumulate each off-diagonal product once. */
    movq 72(%rsi), %rax
    mulq 88(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    addq %r9, %r9
    adcq $0, %r10
    addq %r11, %r9
    adcq $0, %r10
    movq 80(%rsi), %rax
    mulq %rax
    addq %rax, %r9
    adcq %rdx, %r10
    movq %r10, %r11
    movq $0, %r10
    adcq $0, %r10
    movq %r9, 160(%rdi)
    xorq %r9, %r9
    /* Output column 21: accumulate each off-diagonal product once. */
    movq 80(%rsi), %rax
    mulq 88(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    addq %rcx, %rcx
    adcq $0, %r10
    addq %r11, %rcx
    adcq $0, %r10
    movq %r10, %r11
    xorl %r10d, %r10d
    movq %rcx, 168(%rdi)
    xorq %rcx, %rcx
    /* Output column 22: accumulate each off-diagonal product once. */
    addq %r8, %r8
    adcq $0, %r10
    addq %r11, %r8
    adcq $0, %r10
    movq 88(%rsi), %rax
    mulq %rax
    addq %rax, %r8
    adcq %rdx, %r10
    movq %r10, %r11
    movq $0, %r10
    adcq $0, %r10
    movq %r8, 176(%rdi)
    movq %r11, 184(%rdi)
    movq %r11, %rax
    ret
    .cfi_endproc
.size .Lsquare_fixed_12, .-.Lsquare_fixed_12

.p2align 6
.type .Lsquare_fixed_13, @function
.Lsquare_fixed_13:
    .cfi_startproc
    endbr64
    xorl %ecx, %ecx
    xorl %r8d, %r8d
    xorl %r9d, %r9d
    xorl %r10d, %r10d
    movq (%rsi), %rax
    mulq %rax
    movq %rax, (%rdi)
    movq %rdx, %r11
    /* Output column 1: accumulate each off-diagonal product once. */
    movq 0(%rsi), %rax
    mulq 8(%rsi)
    movq %rax, %r8
    movq %rdx, %r9
    addq %r8, %r8
    adcq $0, %r10
    addq %r11, %r8
    adcq $0, %r10
    movq %r10, %r11
    xorl %r10d, %r10d
    movq %r8, 8(%rdi)
    xorq %r8, %r8
    /* Output column 2: accumulate each off-diagonal product once. */
    movq 0(%rsi), %rax
    mulq 16(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    addq %r9, %r9
    adcq $0, %r10
    addq %r11, %r9
    adcq $0, %r10
    movq 8(%rsi), %rax
    mulq %rax
    addq %rax, %r9
    adcq %rdx, %r10
    movq %r10, %r11
    movq $0, %r10
    adcq $0, %r10
    movq %r9, 16(%rdi)
    xorq %r9, %r9
    /* Output column 3: accumulate each off-diagonal product once. */
    movq 0(%rsi), %rax
    mulq 24(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 8(%rsi), %rax
    mulq 16(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    addq %rcx, %rcx
    adcq $0, %r10
    addq %r11, %rcx
    adcq $0, %r10
    movq %r10, %r11
    xorl %r10d, %r10d
    movq %rcx, 24(%rdi)
    xorq %rcx, %rcx
    /* Output column 4: accumulate each off-diagonal product once. */
    movq 0(%rsi), %rax
    mulq 32(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 8(%rsi), %rax
    mulq 24(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    addq %r8, %r8
    adcq $0, %r10
    addq %r11, %r8
    adcq $0, %r10
    movq 16(%rsi), %rax
    mulq %rax
    addq %rax, %r8
    adcq %rdx, %r10
    movq %r10, %r11
    movq $0, %r10
    adcq $0, %r10
    movq %r8, 32(%rdi)
    xorq %r8, %r8
    /* Output column 5: accumulate each off-diagonal product once. */
    movq 0(%rsi), %rax
    mulq 40(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 8(%rsi), %rax
    mulq 32(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 16(%rsi), %rax
    mulq 24(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    addq %r9, %r9
    adcq $0, %r10
    addq %r11, %r9
    adcq $0, %r10
    movq %r10, %r11
    xorl %r10d, %r10d
    movq %r9, 40(%rdi)
    xorq %r9, %r9
    /* Output column 6: accumulate each off-diagonal product once. */
    movq 0(%rsi), %rax
    mulq 48(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 8(%rsi), %rax
    mulq 40(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 16(%rsi), %rax
    mulq 32(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    addq %rcx, %rcx
    adcq $0, %r10
    addq %r11, %rcx
    adcq $0, %r10
    movq 24(%rsi), %rax
    mulq %rax
    addq %rax, %rcx
    adcq %rdx, %r10
    movq %r10, %r11
    movq $0, %r10
    adcq $0, %r10
    movq %rcx, 48(%rdi)
    xorq %rcx, %rcx
    /* Output column 7: accumulate each off-diagonal product once. */
    movq 0(%rsi), %rax
    mulq 56(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 8(%rsi), %rax
    mulq 48(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 16(%rsi), %rax
    mulq 40(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 24(%rsi), %rax
    mulq 32(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    addq %r8, %r8
    adcq $0, %r10
    addq %r11, %r8
    adcq $0, %r10
    movq %r10, %r11
    xorl %r10d, %r10d
    movq %r8, 56(%rdi)
    xorq %r8, %r8
    /* Output column 8: accumulate each off-diagonal product once. */
    movq 0(%rsi), %rax
    mulq 64(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 8(%rsi), %rax
    mulq 56(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 16(%rsi), %rax
    mulq 48(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 24(%rsi), %rax
    mulq 40(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    addq %r9, %r9
    adcq $0, %r10
    addq %r11, %r9
    adcq $0, %r10
    movq 32(%rsi), %rax
    mulq %rax
    addq %rax, %r9
    adcq %rdx, %r10
    movq %r10, %r11
    movq $0, %r10
    adcq $0, %r10
    movq %r9, 64(%rdi)
    xorq %r9, %r9
    /* Output column 9: accumulate each off-diagonal product once. */
    movq 0(%rsi), %rax
    mulq 72(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 8(%rsi), %rax
    mulq 64(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 16(%rsi), %rax
    mulq 56(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 24(%rsi), %rax
    mulq 48(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 32(%rsi), %rax
    mulq 40(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    addq %rcx, %rcx
    adcq $0, %r10
    addq %r11, %rcx
    adcq $0, %r10
    movq %r10, %r11
    xorl %r10d, %r10d
    movq %rcx, 72(%rdi)
    xorq %rcx, %rcx
    /* Output column 10: accumulate each off-diagonal product once. */
    movq 0(%rsi), %rax
    mulq 80(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 8(%rsi), %rax
    mulq 72(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 16(%rsi), %rax
    mulq 64(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 24(%rsi), %rax
    mulq 56(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 32(%rsi), %rax
    mulq 48(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    addq %r8, %r8
    adcq $0, %r10
    addq %r11, %r8
    adcq $0, %r10
    movq 40(%rsi), %rax
    mulq %rax
    addq %rax, %r8
    adcq %rdx, %r10
    movq %r10, %r11
    movq $0, %r10
    adcq $0, %r10
    movq %r8, 80(%rdi)
    xorq %r8, %r8
    /* Output column 11: accumulate each off-diagonal product once. */
    movq 0(%rsi), %rax
    mulq 88(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 8(%rsi), %rax
    mulq 80(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 16(%rsi), %rax
    mulq 72(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 24(%rsi), %rax
    mulq 64(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 32(%rsi), %rax
    mulq 56(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 40(%rsi), %rax
    mulq 48(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    addq %r9, %r9
    adcq $0, %r10
    addq %r11, %r9
    adcq $0, %r10
    movq %r10, %r11
    xorl %r10d, %r10d
    movq %r9, 88(%rdi)
    xorq %r9, %r9
    /* Output column 12: accumulate each off-diagonal product once. */
    movq 0(%rsi), %rax
    mulq 96(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 8(%rsi), %rax
    mulq 88(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 16(%rsi), %rax
    mulq 80(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 24(%rsi), %rax
    mulq 72(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 32(%rsi), %rax
    mulq 64(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 40(%rsi), %rax
    mulq 56(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    addq %rcx, %rcx
    adcq $0, %r10
    addq %r11, %rcx
    adcq $0, %r10
    movq 48(%rsi), %rax
    mulq %rax
    addq %rax, %rcx
    adcq %rdx, %r10
    movq %r10, %r11
    movq $0, %r10
    adcq $0, %r10
    movq %rcx, 96(%rdi)
    xorq %rcx, %rcx
    /* Output column 13: accumulate each off-diagonal product once. */
    movq 8(%rsi), %rax
    mulq 96(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 16(%rsi), %rax
    mulq 88(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 24(%rsi), %rax
    mulq 80(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 32(%rsi), %rax
    mulq 72(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 40(%rsi), %rax
    mulq 64(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 48(%rsi), %rax
    mulq 56(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    addq %r8, %r8
    adcq $0, %r10
    addq %r11, %r8
    adcq $0, %r10
    movq %r10, %r11
    xorl %r10d, %r10d
    movq %r8, 104(%rdi)
    xorq %r8, %r8
    /* Output column 14: accumulate each off-diagonal product once. */
    movq 16(%rsi), %rax
    mulq 96(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 24(%rsi), %rax
    mulq 88(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 32(%rsi), %rax
    mulq 80(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 40(%rsi), %rax
    mulq 72(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 48(%rsi), %rax
    mulq 64(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    addq %r9, %r9
    adcq $0, %r10
    addq %r11, %r9
    adcq $0, %r10
    movq 56(%rsi), %rax
    mulq %rax
    addq %rax, %r9
    adcq %rdx, %r10
    movq %r10, %r11
    movq $0, %r10
    adcq $0, %r10
    movq %r9, 112(%rdi)
    xorq %r9, %r9
    /* Output column 15: accumulate each off-diagonal product once. */
    movq 24(%rsi), %rax
    mulq 96(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 32(%rsi), %rax
    mulq 88(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 40(%rsi), %rax
    mulq 80(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 48(%rsi), %rax
    mulq 72(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 56(%rsi), %rax
    mulq 64(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    addq %rcx, %rcx
    adcq $0, %r10
    addq %r11, %rcx
    adcq $0, %r10
    movq %r10, %r11
    xorl %r10d, %r10d
    movq %rcx, 120(%rdi)
    xorq %rcx, %rcx
    /* Output column 16: accumulate each off-diagonal product once. */
    movq 32(%rsi), %rax
    mulq 96(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 40(%rsi), %rax
    mulq 88(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 48(%rsi), %rax
    mulq 80(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 56(%rsi), %rax
    mulq 72(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    addq %r8, %r8
    adcq $0, %r10
    addq %r11, %r8
    adcq $0, %r10
    movq 64(%rsi), %rax
    mulq %rax
    addq %rax, %r8
    adcq %rdx, %r10
    movq %r10, %r11
    movq $0, %r10
    adcq $0, %r10
    movq %r8, 128(%rdi)
    xorq %r8, %r8
    /* Output column 17: accumulate each off-diagonal product once. */
    movq 40(%rsi), %rax
    mulq 96(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 48(%rsi), %rax
    mulq 88(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 56(%rsi), %rax
    mulq 80(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 64(%rsi), %rax
    mulq 72(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    addq %r9, %r9
    adcq $0, %r10
    addq %r11, %r9
    adcq $0, %r10
    movq %r10, %r11
    xorl %r10d, %r10d
    movq %r9, 136(%rdi)
    xorq %r9, %r9
    /* Output column 18: accumulate each off-diagonal product once. */
    movq 48(%rsi), %rax
    mulq 96(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 56(%rsi), %rax
    mulq 88(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 64(%rsi), %rax
    mulq 80(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    addq %rcx, %rcx
    adcq $0, %r10
    addq %r11, %rcx
    adcq $0, %r10
    movq 72(%rsi), %rax
    mulq %rax
    addq %rax, %rcx
    adcq %rdx, %r10
    movq %r10, %r11
    movq $0, %r10
    adcq $0, %r10
    movq %rcx, 144(%rdi)
    xorq %rcx, %rcx
    /* Output column 19: accumulate each off-diagonal product once. */
    movq 56(%rsi), %rax
    mulq 96(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 64(%rsi), %rax
    mulq 88(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 72(%rsi), %rax
    mulq 80(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    addq %r8, %r8
    adcq $0, %r10
    addq %r11, %r8
    adcq $0, %r10
    movq %r10, %r11
    xorl %r10d, %r10d
    movq %r8, 152(%rdi)
    xorq %r8, %r8
    /* Output column 20: accumulate each off-diagonal product once. */
    movq 64(%rsi), %rax
    mulq 96(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 72(%rsi), %rax
    mulq 88(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    addq %r9, %r9
    adcq $0, %r10
    addq %r11, %r9
    adcq $0, %r10
    movq 80(%rsi), %rax
    mulq %rax
    addq %rax, %r9
    adcq %rdx, %r10
    movq %r10, %r11
    movq $0, %r10
    adcq $0, %r10
    movq %r9, 160(%rdi)
    xorq %r9, %r9
    /* Output column 21: accumulate each off-diagonal product once. */
    movq 72(%rsi), %rax
    mulq 96(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 80(%rsi), %rax
    mulq 88(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    addq %rcx, %rcx
    adcq $0, %r10
    addq %r11, %rcx
    adcq $0, %r10
    movq %r10, %r11
    xorl %r10d, %r10d
    movq %rcx, 168(%rdi)
    xorq %rcx, %rcx
    /* Output column 22: accumulate each off-diagonal product once. */
    movq 80(%rsi), %rax
    mulq 96(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    addq %r8, %r8
    adcq $0, %r10
    addq %r11, %r8
    adcq $0, %r10
    movq 88(%rsi), %rax
    mulq %rax
    addq %rax, %r8
    adcq %rdx, %r10
    movq %r10, %r11
    movq $0, %r10
    adcq $0, %r10
    movq %r8, 176(%rdi)
    xorq %r8, %r8
    /* Output column 23: accumulate each off-diagonal product once. */
    movq 88(%rsi), %rax
    mulq 96(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    addq %r9, %r9
    adcq $0, %r10
    addq %r11, %r9
    adcq $0, %r10
    movq %r10, %r11
    xorl %r10d, %r10d
    movq %r9, 184(%rdi)
    xorq %r9, %r9
    /* Output column 24: accumulate each off-diagonal product once. */
    addq %rcx, %rcx
    adcq $0, %r10
    addq %r11, %rcx
    adcq $0, %r10
    movq 96(%rsi), %rax
    mulq %rax
    addq %rax, %rcx
    adcq %rdx, %r10
    movq %r10, %r11
    movq $0, %r10
    adcq $0, %r10
    movq %rcx, 192(%rdi)
    movq %r11, 200(%rdi)
    movq %r11, %rax
    ret
    .cfi_endproc
.size .Lsquare_fixed_13, .-.Lsquare_fixed_13

.p2align 6
.type .Lsquare_fixed_14, @function
.Lsquare_fixed_14:
    .cfi_startproc
    endbr64
    xorl %ecx, %ecx
    xorl %r8d, %r8d
    xorl %r9d, %r9d
    xorl %r10d, %r10d
    movq (%rsi), %rax
    mulq %rax
    movq %rax, (%rdi)
    movq %rdx, %r11
    /* Output column 1: accumulate each off-diagonal product once. */
    movq 0(%rsi), %rax
    mulq 8(%rsi)
    movq %rax, %r8
    movq %rdx, %r9
    addq %r8, %r8
    adcq $0, %r10
    addq %r11, %r8
    adcq $0, %r10
    movq %r10, %r11
    xorl %r10d, %r10d
    movq %r8, 8(%rdi)
    xorq %r8, %r8
    /* Output column 2: accumulate each off-diagonal product once. */
    movq 0(%rsi), %rax
    mulq 16(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    addq %r9, %r9
    adcq $0, %r10
    addq %r11, %r9
    adcq $0, %r10
    movq 8(%rsi), %rax
    mulq %rax
    addq %rax, %r9
    adcq %rdx, %r10
    movq %r10, %r11
    movq $0, %r10
    adcq $0, %r10
    movq %r9, 16(%rdi)
    xorq %r9, %r9
    /* Output column 3: accumulate each off-diagonal product once. */
    movq 0(%rsi), %rax
    mulq 24(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 8(%rsi), %rax
    mulq 16(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    addq %rcx, %rcx
    adcq $0, %r10
    addq %r11, %rcx
    adcq $0, %r10
    movq %r10, %r11
    xorl %r10d, %r10d
    movq %rcx, 24(%rdi)
    xorq %rcx, %rcx
    /* Output column 4: accumulate each off-diagonal product once. */
    movq 0(%rsi), %rax
    mulq 32(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 8(%rsi), %rax
    mulq 24(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    addq %r8, %r8
    adcq $0, %r10
    addq %r11, %r8
    adcq $0, %r10
    movq 16(%rsi), %rax
    mulq %rax
    addq %rax, %r8
    adcq %rdx, %r10
    movq %r10, %r11
    movq $0, %r10
    adcq $0, %r10
    movq %r8, 32(%rdi)
    xorq %r8, %r8
    /* Output column 5: accumulate each off-diagonal product once. */
    movq 0(%rsi), %rax
    mulq 40(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 8(%rsi), %rax
    mulq 32(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 16(%rsi), %rax
    mulq 24(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    addq %r9, %r9
    adcq $0, %r10
    addq %r11, %r9
    adcq $0, %r10
    movq %r10, %r11
    xorl %r10d, %r10d
    movq %r9, 40(%rdi)
    xorq %r9, %r9
    /* Output column 6: accumulate each off-diagonal product once. */
    movq 0(%rsi), %rax
    mulq 48(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 8(%rsi), %rax
    mulq 40(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 16(%rsi), %rax
    mulq 32(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    addq %rcx, %rcx
    adcq $0, %r10
    addq %r11, %rcx
    adcq $0, %r10
    movq 24(%rsi), %rax
    mulq %rax
    addq %rax, %rcx
    adcq %rdx, %r10
    movq %r10, %r11
    movq $0, %r10
    adcq $0, %r10
    movq %rcx, 48(%rdi)
    xorq %rcx, %rcx
    /* Output column 7: accumulate each off-diagonal product once. */
    movq 0(%rsi), %rax
    mulq 56(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 8(%rsi), %rax
    mulq 48(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 16(%rsi), %rax
    mulq 40(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 24(%rsi), %rax
    mulq 32(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    addq %r8, %r8
    adcq $0, %r10
    addq %r11, %r8
    adcq $0, %r10
    movq %r10, %r11
    xorl %r10d, %r10d
    movq %r8, 56(%rdi)
    xorq %r8, %r8
    /* Output column 8: accumulate each off-diagonal product once. */
    movq 0(%rsi), %rax
    mulq 64(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 8(%rsi), %rax
    mulq 56(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 16(%rsi), %rax
    mulq 48(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 24(%rsi), %rax
    mulq 40(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    addq %r9, %r9
    adcq $0, %r10
    addq %r11, %r9
    adcq $0, %r10
    movq 32(%rsi), %rax
    mulq %rax
    addq %rax, %r9
    adcq %rdx, %r10
    movq %r10, %r11
    movq $0, %r10
    adcq $0, %r10
    movq %r9, 64(%rdi)
    xorq %r9, %r9
    /* Output column 9: accumulate each off-diagonal product once. */
    movq 0(%rsi), %rax
    mulq 72(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 8(%rsi), %rax
    mulq 64(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 16(%rsi), %rax
    mulq 56(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 24(%rsi), %rax
    mulq 48(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 32(%rsi), %rax
    mulq 40(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    addq %rcx, %rcx
    adcq $0, %r10
    addq %r11, %rcx
    adcq $0, %r10
    movq %r10, %r11
    xorl %r10d, %r10d
    movq %rcx, 72(%rdi)
    xorq %rcx, %rcx
    /* Output column 10: accumulate each off-diagonal product once. */
    movq 0(%rsi), %rax
    mulq 80(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 8(%rsi), %rax
    mulq 72(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 16(%rsi), %rax
    mulq 64(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 24(%rsi), %rax
    mulq 56(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 32(%rsi), %rax
    mulq 48(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    addq %r8, %r8
    adcq $0, %r10
    addq %r11, %r8
    adcq $0, %r10
    movq 40(%rsi), %rax
    mulq %rax
    addq %rax, %r8
    adcq %rdx, %r10
    movq %r10, %r11
    movq $0, %r10
    adcq $0, %r10
    movq %r8, 80(%rdi)
    xorq %r8, %r8
    /* Output column 11: accumulate each off-diagonal product once. */
    movq 0(%rsi), %rax
    mulq 88(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 8(%rsi), %rax
    mulq 80(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 16(%rsi), %rax
    mulq 72(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 24(%rsi), %rax
    mulq 64(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 32(%rsi), %rax
    mulq 56(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 40(%rsi), %rax
    mulq 48(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    addq %r9, %r9
    adcq $0, %r10
    addq %r11, %r9
    adcq $0, %r10
    movq %r10, %r11
    xorl %r10d, %r10d
    movq %r9, 88(%rdi)
    xorq %r9, %r9
    /* Output column 12: accumulate each off-diagonal product once. */
    movq 0(%rsi), %rax
    mulq 96(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 8(%rsi), %rax
    mulq 88(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 16(%rsi), %rax
    mulq 80(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 24(%rsi), %rax
    mulq 72(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 32(%rsi), %rax
    mulq 64(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 40(%rsi), %rax
    mulq 56(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    addq %rcx, %rcx
    adcq $0, %r10
    addq %r11, %rcx
    adcq $0, %r10
    movq 48(%rsi), %rax
    mulq %rax
    addq %rax, %rcx
    adcq %rdx, %r10
    movq %r10, %r11
    movq $0, %r10
    adcq $0, %r10
    movq %rcx, 96(%rdi)
    xorq %rcx, %rcx
    /* Output column 13: accumulate each off-diagonal product once. */
    movq 0(%rsi), %rax
    mulq 104(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 8(%rsi), %rax
    mulq 96(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 16(%rsi), %rax
    mulq 88(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 24(%rsi), %rax
    mulq 80(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 32(%rsi), %rax
    mulq 72(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 40(%rsi), %rax
    mulq 64(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 48(%rsi), %rax
    mulq 56(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    addq %r8, %r8
    adcq $0, %r10
    addq %r11, %r8
    adcq $0, %r10
    movq %r10, %r11
    xorl %r10d, %r10d
    movq %r8, 104(%rdi)
    xorq %r8, %r8
    /* Output column 14: accumulate each off-diagonal product once. */
    movq 8(%rsi), %rax
    mulq 104(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 16(%rsi), %rax
    mulq 96(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 24(%rsi), %rax
    mulq 88(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 32(%rsi), %rax
    mulq 80(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 40(%rsi), %rax
    mulq 72(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 48(%rsi), %rax
    mulq 64(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    addq %r9, %r9
    adcq $0, %r10
    addq %r11, %r9
    adcq $0, %r10
    movq 56(%rsi), %rax
    mulq %rax
    addq %rax, %r9
    adcq %rdx, %r10
    movq %r10, %r11
    movq $0, %r10
    adcq $0, %r10
    movq %r9, 112(%rdi)
    xorq %r9, %r9
    /* Output column 15: accumulate each off-diagonal product once. */
    movq 16(%rsi), %rax
    mulq 104(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 24(%rsi), %rax
    mulq 96(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 32(%rsi), %rax
    mulq 88(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 40(%rsi), %rax
    mulq 80(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 48(%rsi), %rax
    mulq 72(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 56(%rsi), %rax
    mulq 64(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    addq %rcx, %rcx
    adcq $0, %r10
    addq %r11, %rcx
    adcq $0, %r10
    movq %r10, %r11
    xorl %r10d, %r10d
    movq %rcx, 120(%rdi)
    xorq %rcx, %rcx
    /* Output column 16: accumulate each off-diagonal product once. */
    movq 24(%rsi), %rax
    mulq 104(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 32(%rsi), %rax
    mulq 96(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 40(%rsi), %rax
    mulq 88(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 48(%rsi), %rax
    mulq 80(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 56(%rsi), %rax
    mulq 72(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    addq %r8, %r8
    adcq $0, %r10
    addq %r11, %r8
    adcq $0, %r10
    movq 64(%rsi), %rax
    mulq %rax
    addq %rax, %r8
    adcq %rdx, %r10
    movq %r10, %r11
    movq $0, %r10
    adcq $0, %r10
    movq %r8, 128(%rdi)
    xorq %r8, %r8
    /* Output column 17: accumulate each off-diagonal product once. */
    movq 32(%rsi), %rax
    mulq 104(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 40(%rsi), %rax
    mulq 96(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 48(%rsi), %rax
    mulq 88(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 56(%rsi), %rax
    mulq 80(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 64(%rsi), %rax
    mulq 72(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    addq %r9, %r9
    adcq $0, %r10
    addq %r11, %r9
    adcq $0, %r10
    movq %r10, %r11
    xorl %r10d, %r10d
    movq %r9, 136(%rdi)
    xorq %r9, %r9
    /* Output column 18: accumulate each off-diagonal product once. */
    movq 40(%rsi), %rax
    mulq 104(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 48(%rsi), %rax
    mulq 96(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 56(%rsi), %rax
    mulq 88(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 64(%rsi), %rax
    mulq 80(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    addq %rcx, %rcx
    adcq $0, %r10
    addq %r11, %rcx
    adcq $0, %r10
    movq 72(%rsi), %rax
    mulq %rax
    addq %rax, %rcx
    adcq %rdx, %r10
    movq %r10, %r11
    movq $0, %r10
    adcq $0, %r10
    movq %rcx, 144(%rdi)
    xorq %rcx, %rcx
    /* Output column 19: accumulate each off-diagonal product once. */
    movq 48(%rsi), %rax
    mulq 104(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 56(%rsi), %rax
    mulq 96(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 64(%rsi), %rax
    mulq 88(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 72(%rsi), %rax
    mulq 80(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    addq %r8, %r8
    adcq $0, %r10
    addq %r11, %r8
    adcq $0, %r10
    movq %r10, %r11
    xorl %r10d, %r10d
    movq %r8, 152(%rdi)
    xorq %r8, %r8
    /* Output column 20: accumulate each off-diagonal product once. */
    movq 56(%rsi), %rax
    mulq 104(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 64(%rsi), %rax
    mulq 96(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 72(%rsi), %rax
    mulq 88(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    addq %r9, %r9
    adcq $0, %r10
    addq %r11, %r9
    adcq $0, %r10
    movq 80(%rsi), %rax
    mulq %rax
    addq %rax, %r9
    adcq %rdx, %r10
    movq %r10, %r11
    movq $0, %r10
    adcq $0, %r10
    movq %r9, 160(%rdi)
    xorq %r9, %r9
    /* Output column 21: accumulate each off-diagonal product once. */
    movq 64(%rsi), %rax
    mulq 104(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 72(%rsi), %rax
    mulq 96(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 80(%rsi), %rax
    mulq 88(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    addq %rcx, %rcx
    adcq $0, %r10
    addq %r11, %rcx
    adcq $0, %r10
    movq %r10, %r11
    xorl %r10d, %r10d
    movq %rcx, 168(%rdi)
    xorq %rcx, %rcx
    /* Output column 22: accumulate each off-diagonal product once. */
    movq 72(%rsi), %rax
    mulq 104(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 80(%rsi), %rax
    mulq 96(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    addq %r8, %r8
    adcq $0, %r10
    addq %r11, %r8
    adcq $0, %r10
    movq 88(%rsi), %rax
    mulq %rax
    addq %rax, %r8
    adcq %rdx, %r10
    movq %r10, %r11
    movq $0, %r10
    adcq $0, %r10
    movq %r8, 176(%rdi)
    xorq %r8, %r8
    /* Output column 23: accumulate each off-diagonal product once. */
    movq 80(%rsi), %rax
    mulq 104(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 88(%rsi), %rax
    mulq 96(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    addq %r9, %r9
    adcq $0, %r10
    addq %r11, %r9
    adcq $0, %r10
    movq %r10, %r11
    xorl %r10d, %r10d
    movq %r9, 184(%rdi)
    xorq %r9, %r9
    /* Output column 24: accumulate each off-diagonal product once. */
    movq 88(%rsi), %rax
    mulq 104(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    addq %rcx, %rcx
    adcq $0, %r10
    addq %r11, %rcx
    adcq $0, %r10
    movq 96(%rsi), %rax
    mulq %rax
    addq %rax, %rcx
    adcq %rdx, %r10
    movq %r10, %r11
    movq $0, %r10
    adcq $0, %r10
    movq %rcx, 192(%rdi)
    xorq %rcx, %rcx
    /* Output column 25: accumulate each off-diagonal product once. */
    movq 96(%rsi), %rax
    mulq 104(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    addq %r8, %r8
    adcq $0, %r10
    addq %r11, %r8
    adcq $0, %r10
    movq %r10, %r11
    xorl %r10d, %r10d
    movq %r8, 200(%rdi)
    xorq %r8, %r8
    /* Output column 26: accumulate each off-diagonal product once. */
    addq %r9, %r9
    adcq $0, %r10
    addq %r11, %r9
    adcq $0, %r10
    movq 104(%rsi), %rax
    mulq %rax
    addq %rax, %r9
    adcq %rdx, %r10
    movq %r10, %r11
    movq $0, %r10
    adcq $0, %r10
    movq %r9, 208(%rdi)
    movq %r11, 216(%rdi)
    movq %r11, %rax
    ret
    .cfi_endproc
.size .Lsquare_fixed_14, .-.Lsquare_fixed_14

.p2align 6
.type .Lsquare_fixed_15, @function
.Lsquare_fixed_15:
    .cfi_startproc
    endbr64
    xorl %ecx, %ecx
    xorl %r8d, %r8d
    xorl %r9d, %r9d
    xorl %r10d, %r10d
    movq (%rsi), %rax
    mulq %rax
    movq %rax, (%rdi)
    movq %rdx, %r11
    /* Output column 1: accumulate each off-diagonal product once. */
    movq 0(%rsi), %rax
    mulq 8(%rsi)
    movq %rax, %r8
    movq %rdx, %r9
    addq %r8, %r8
    adcq $0, %r10
    addq %r11, %r8
    adcq $0, %r10
    movq %r10, %r11
    xorl %r10d, %r10d
    movq %r8, 8(%rdi)
    xorq %r8, %r8
    /* Output column 2: accumulate each off-diagonal product once. */
    movq 0(%rsi), %rax
    mulq 16(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    addq %r9, %r9
    adcq $0, %r10
    addq %r11, %r9
    adcq $0, %r10
    movq 8(%rsi), %rax
    mulq %rax
    addq %rax, %r9
    adcq %rdx, %r10
    movq %r10, %r11
    movq $0, %r10
    adcq $0, %r10
    movq %r9, 16(%rdi)
    xorq %r9, %r9
    /* Output column 3: accumulate each off-diagonal product once. */
    movq 0(%rsi), %rax
    mulq 24(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 8(%rsi), %rax
    mulq 16(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    addq %rcx, %rcx
    adcq $0, %r10
    addq %r11, %rcx
    adcq $0, %r10
    movq %r10, %r11
    xorl %r10d, %r10d
    movq %rcx, 24(%rdi)
    xorq %rcx, %rcx
    /* Output column 4: accumulate each off-diagonal product once. */
    movq 0(%rsi), %rax
    mulq 32(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 8(%rsi), %rax
    mulq 24(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    addq %r8, %r8
    adcq $0, %r10
    addq %r11, %r8
    adcq $0, %r10
    movq 16(%rsi), %rax
    mulq %rax
    addq %rax, %r8
    adcq %rdx, %r10
    movq %r10, %r11
    movq $0, %r10
    adcq $0, %r10
    movq %r8, 32(%rdi)
    xorq %r8, %r8
    /* Output column 5: accumulate each off-diagonal product once. */
    movq 0(%rsi), %rax
    mulq 40(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 8(%rsi), %rax
    mulq 32(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 16(%rsi), %rax
    mulq 24(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    addq %r9, %r9
    adcq $0, %r10
    addq %r11, %r9
    adcq $0, %r10
    movq %r10, %r11
    xorl %r10d, %r10d
    movq %r9, 40(%rdi)
    xorq %r9, %r9
    /* Output column 6: accumulate each off-diagonal product once. */
    movq 0(%rsi), %rax
    mulq 48(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 8(%rsi), %rax
    mulq 40(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 16(%rsi), %rax
    mulq 32(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    addq %rcx, %rcx
    adcq $0, %r10
    addq %r11, %rcx
    adcq $0, %r10
    movq 24(%rsi), %rax
    mulq %rax
    addq %rax, %rcx
    adcq %rdx, %r10
    movq %r10, %r11
    movq $0, %r10
    adcq $0, %r10
    movq %rcx, 48(%rdi)
    xorq %rcx, %rcx
    /* Output column 7: accumulate each off-diagonal product once. */
    movq 0(%rsi), %rax
    mulq 56(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 8(%rsi), %rax
    mulq 48(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 16(%rsi), %rax
    mulq 40(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 24(%rsi), %rax
    mulq 32(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    addq %r8, %r8
    adcq $0, %r10
    addq %r11, %r8
    adcq $0, %r10
    movq %r10, %r11
    xorl %r10d, %r10d
    movq %r8, 56(%rdi)
    xorq %r8, %r8
    /* Output column 8: accumulate each off-diagonal product once. */
    movq 0(%rsi), %rax
    mulq 64(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 8(%rsi), %rax
    mulq 56(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 16(%rsi), %rax
    mulq 48(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 24(%rsi), %rax
    mulq 40(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    addq %r9, %r9
    adcq $0, %r10
    addq %r11, %r9
    adcq $0, %r10
    movq 32(%rsi), %rax
    mulq %rax
    addq %rax, %r9
    adcq %rdx, %r10
    movq %r10, %r11
    movq $0, %r10
    adcq $0, %r10
    movq %r9, 64(%rdi)
    xorq %r9, %r9
    /* Output column 9: accumulate each off-diagonal product once. */
    movq 0(%rsi), %rax
    mulq 72(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 8(%rsi), %rax
    mulq 64(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 16(%rsi), %rax
    mulq 56(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 24(%rsi), %rax
    mulq 48(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 32(%rsi), %rax
    mulq 40(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    addq %rcx, %rcx
    adcq $0, %r10
    addq %r11, %rcx
    adcq $0, %r10
    movq %r10, %r11
    xorl %r10d, %r10d
    movq %rcx, 72(%rdi)
    xorq %rcx, %rcx
    /* Output column 10: accumulate each off-diagonal product once. */
    movq 0(%rsi), %rax
    mulq 80(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 8(%rsi), %rax
    mulq 72(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 16(%rsi), %rax
    mulq 64(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 24(%rsi), %rax
    mulq 56(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 32(%rsi), %rax
    mulq 48(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    addq %r8, %r8
    adcq $0, %r10
    addq %r11, %r8
    adcq $0, %r10
    movq 40(%rsi), %rax
    mulq %rax
    addq %rax, %r8
    adcq %rdx, %r10
    movq %r10, %r11
    movq $0, %r10
    adcq $0, %r10
    movq %r8, 80(%rdi)
    xorq %r8, %r8
    /* Output column 11: accumulate each off-diagonal product once. */
    movq 0(%rsi), %rax
    mulq 88(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 8(%rsi), %rax
    mulq 80(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 16(%rsi), %rax
    mulq 72(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 24(%rsi), %rax
    mulq 64(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 32(%rsi), %rax
    mulq 56(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 40(%rsi), %rax
    mulq 48(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    addq %r9, %r9
    adcq $0, %r10
    addq %r11, %r9
    adcq $0, %r10
    movq %r10, %r11
    xorl %r10d, %r10d
    movq %r9, 88(%rdi)
    xorq %r9, %r9
    /* Output column 12: accumulate each off-diagonal product once. */
    movq 0(%rsi), %rax
    mulq 96(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 8(%rsi), %rax
    mulq 88(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 16(%rsi), %rax
    mulq 80(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 24(%rsi), %rax
    mulq 72(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 32(%rsi), %rax
    mulq 64(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 40(%rsi), %rax
    mulq 56(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    addq %rcx, %rcx
    adcq $0, %r10
    addq %r11, %rcx
    adcq $0, %r10
    movq 48(%rsi), %rax
    mulq %rax
    addq %rax, %rcx
    adcq %rdx, %r10
    movq %r10, %r11
    movq $0, %r10
    adcq $0, %r10
    movq %rcx, 96(%rdi)
    xorq %rcx, %rcx
    /* Output column 13: accumulate each off-diagonal product once. */
    movq 0(%rsi), %rax
    mulq 104(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 8(%rsi), %rax
    mulq 96(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 16(%rsi), %rax
    mulq 88(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 24(%rsi), %rax
    mulq 80(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 32(%rsi), %rax
    mulq 72(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 40(%rsi), %rax
    mulq 64(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 48(%rsi), %rax
    mulq 56(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    addq %r8, %r8
    adcq $0, %r10
    addq %r11, %r8
    adcq $0, %r10
    movq %r10, %r11
    xorl %r10d, %r10d
    movq %r8, 104(%rdi)
    xorq %r8, %r8
    /* Output column 14: accumulate each off-diagonal product once. */
    movq 0(%rsi), %rax
    mulq 112(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 8(%rsi), %rax
    mulq 104(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 16(%rsi), %rax
    mulq 96(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 24(%rsi), %rax
    mulq 88(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 32(%rsi), %rax
    mulq 80(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 40(%rsi), %rax
    mulq 72(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 48(%rsi), %rax
    mulq 64(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    addq %r9, %r9
    adcq $0, %r10
    addq %r11, %r9
    adcq $0, %r10
    movq 56(%rsi), %rax
    mulq %rax
    addq %rax, %r9
    adcq %rdx, %r10
    movq %r10, %r11
    movq $0, %r10
    adcq $0, %r10
    movq %r9, 112(%rdi)
    xorq %r9, %r9
    /* Output column 15: accumulate each off-diagonal product once. */
    movq 8(%rsi), %rax
    mulq 112(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 16(%rsi), %rax
    mulq 104(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 24(%rsi), %rax
    mulq 96(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 32(%rsi), %rax
    mulq 88(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 40(%rsi), %rax
    mulq 80(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 48(%rsi), %rax
    mulq 72(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 56(%rsi), %rax
    mulq 64(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    addq %rcx, %rcx
    adcq $0, %r10
    addq %r11, %rcx
    adcq $0, %r10
    movq %r10, %r11
    xorl %r10d, %r10d
    movq %rcx, 120(%rdi)
    xorq %rcx, %rcx
    /* Output column 16: accumulate each off-diagonal product once. */
    movq 16(%rsi), %rax
    mulq 112(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 24(%rsi), %rax
    mulq 104(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 32(%rsi), %rax
    mulq 96(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 40(%rsi), %rax
    mulq 88(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 48(%rsi), %rax
    mulq 80(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 56(%rsi), %rax
    mulq 72(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    addq %r8, %r8
    adcq $0, %r10
    addq %r11, %r8
    adcq $0, %r10
    movq 64(%rsi), %rax
    mulq %rax
    addq %rax, %r8
    adcq %rdx, %r10
    movq %r10, %r11
    movq $0, %r10
    adcq $0, %r10
    movq %r8, 128(%rdi)
    xorq %r8, %r8
    /* Output column 17: accumulate each off-diagonal product once. */
    movq 24(%rsi), %rax
    mulq 112(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 32(%rsi), %rax
    mulq 104(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 40(%rsi), %rax
    mulq 96(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 48(%rsi), %rax
    mulq 88(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 56(%rsi), %rax
    mulq 80(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 64(%rsi), %rax
    mulq 72(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    addq %r9, %r9
    adcq $0, %r10
    addq %r11, %r9
    adcq $0, %r10
    movq %r10, %r11
    xorl %r10d, %r10d
    movq %r9, 136(%rdi)
    xorq %r9, %r9
    /* Output column 18: accumulate each off-diagonal product once. */
    movq 32(%rsi), %rax
    mulq 112(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 40(%rsi), %rax
    mulq 104(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 48(%rsi), %rax
    mulq 96(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 56(%rsi), %rax
    mulq 88(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 64(%rsi), %rax
    mulq 80(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    addq %rcx, %rcx
    adcq $0, %r10
    addq %r11, %rcx
    adcq $0, %r10
    movq 72(%rsi), %rax
    mulq %rax
    addq %rax, %rcx
    adcq %rdx, %r10
    movq %r10, %r11
    movq $0, %r10
    adcq $0, %r10
    movq %rcx, 144(%rdi)
    xorq %rcx, %rcx
    /* Output column 19: accumulate each off-diagonal product once. */
    movq 40(%rsi), %rax
    mulq 112(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 48(%rsi), %rax
    mulq 104(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 56(%rsi), %rax
    mulq 96(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 64(%rsi), %rax
    mulq 88(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 72(%rsi), %rax
    mulq 80(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    addq %r8, %r8
    adcq $0, %r10
    addq %r11, %r8
    adcq $0, %r10
    movq %r10, %r11
    xorl %r10d, %r10d
    movq %r8, 152(%rdi)
    xorq %r8, %r8
    /* Output column 20: accumulate each off-diagonal product once. */
    movq 48(%rsi), %rax
    mulq 112(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 56(%rsi), %rax
    mulq 104(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 64(%rsi), %rax
    mulq 96(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 72(%rsi), %rax
    mulq 88(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    addq %r9, %r9
    adcq $0, %r10
    addq %r11, %r9
    adcq $0, %r10
    movq 80(%rsi), %rax
    mulq %rax
    addq %rax, %r9
    adcq %rdx, %r10
    movq %r10, %r11
    movq $0, %r10
    adcq $0, %r10
    movq %r9, 160(%rdi)
    xorq %r9, %r9
    /* Output column 21: accumulate each off-diagonal product once. */
    movq 56(%rsi), %rax
    mulq 112(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 64(%rsi), %rax
    mulq 104(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 72(%rsi), %rax
    mulq 96(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 80(%rsi), %rax
    mulq 88(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    addq %rcx, %rcx
    adcq $0, %r10
    addq %r11, %rcx
    adcq $0, %r10
    movq %r10, %r11
    xorl %r10d, %r10d
    movq %rcx, 168(%rdi)
    xorq %rcx, %rcx
    /* Output column 22: accumulate each off-diagonal product once. */
    movq 64(%rsi), %rax
    mulq 112(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 72(%rsi), %rax
    mulq 104(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 80(%rsi), %rax
    mulq 96(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    addq %r8, %r8
    adcq $0, %r10
    addq %r11, %r8
    adcq $0, %r10
    movq 88(%rsi), %rax
    mulq %rax
    addq %rax, %r8
    adcq %rdx, %r10
    movq %r10, %r11
    movq $0, %r10
    adcq $0, %r10
    movq %r8, 176(%rdi)
    xorq %r8, %r8
    /* Output column 23: accumulate each off-diagonal product once. */
    movq 72(%rsi), %rax
    mulq 112(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 80(%rsi), %rax
    mulq 104(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 88(%rsi), %rax
    mulq 96(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    addq %r9, %r9
    adcq $0, %r10
    addq %r11, %r9
    adcq $0, %r10
    movq %r10, %r11
    xorl %r10d, %r10d
    movq %r9, 184(%rdi)
    xorq %r9, %r9
    /* Output column 24: accumulate each off-diagonal product once. */
    movq 80(%rsi), %rax
    mulq 112(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 88(%rsi), %rax
    mulq 104(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    addq %rcx, %rcx
    adcq $0, %r10
    addq %r11, %rcx
    adcq $0, %r10
    movq 96(%rsi), %rax
    mulq %rax
    addq %rax, %rcx
    adcq %rdx, %r10
    movq %r10, %r11
    movq $0, %r10
    adcq $0, %r10
    movq %rcx, 192(%rdi)
    xorq %rcx, %rcx
    /* Output column 25: accumulate each off-diagonal product once. */
    movq 88(%rsi), %rax
    mulq 112(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 96(%rsi), %rax
    mulq 104(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    addq %r8, %r8
    adcq $0, %r10
    addq %r11, %r8
    adcq $0, %r10
    movq %r10, %r11
    xorl %r10d, %r10d
    movq %r8, 200(%rdi)
    xorq %r8, %r8
    /* Output column 26: accumulate each off-diagonal product once. */
    movq 96(%rsi), %rax
    mulq 112(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    addq %r9, %r9
    adcq $0, %r10
    addq %r11, %r9
    adcq $0, %r10
    movq 104(%rsi), %rax
    mulq %rax
    addq %rax, %r9
    adcq %rdx, %r10
    movq %r10, %r11
    movq $0, %r10
    adcq $0, %r10
    movq %r9, 208(%rdi)
    xorq %r9, %r9
    /* Output column 27: accumulate each off-diagonal product once. */
    movq 104(%rsi), %rax
    mulq 112(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    addq %rcx, %rcx
    adcq $0, %r10
    addq %r11, %rcx
    adcq $0, %r10
    movq %r10, %r11
    xorl %r10d, %r10d
    movq %rcx, 216(%rdi)
    xorq %rcx, %rcx
    /* Output column 28: accumulate each off-diagonal product once. */
    addq %r8, %r8
    adcq $0, %r10
    addq %r11, %r8
    adcq $0, %r10
    movq 112(%rsi), %rax
    mulq %rax
    addq %rax, %r8
    adcq %rdx, %r10
    movq %r10, %r11
    movq $0, %r10
    adcq $0, %r10
    movq %r8, 224(%rdi)
    movq %r11, 232(%rdi)
    movq %r11, %rax
    ret
    .cfi_endproc
.size .Lsquare_fixed_15, .-.Lsquare_fixed_15

.p2align 6
.type .Lsquare_fixed_16, @function
.Lsquare_fixed_16:
    .cfi_startproc
    endbr64
    xorl %ecx, %ecx
    xorl %r8d, %r8d
    xorl %r9d, %r9d
    xorl %r10d, %r10d
    movq (%rsi), %rax
    mulq %rax
    movq %rax, (%rdi)
    movq %rdx, %r11
    /* Output column 1: accumulate each off-diagonal product once. */
    movq 0(%rsi), %rax
    mulq 8(%rsi)
    movq %rax, %r8
    movq %rdx, %r9
    addq %r8, %r8
    adcq $0, %r10
    addq %r11, %r8
    adcq $0, %r10
    movq %r10, %r11
    xorl %r10d, %r10d
    movq %r8, 8(%rdi)
    xorq %r8, %r8
    /* Output column 2: accumulate each off-diagonal product once. */
    movq 0(%rsi), %rax
    mulq 16(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    addq %r9, %r9
    adcq $0, %r10
    addq %r11, %r9
    adcq $0, %r10
    movq 8(%rsi), %rax
    mulq %rax
    addq %rax, %r9
    adcq %rdx, %r10
    movq %r10, %r11
    movq $0, %r10
    adcq $0, %r10
    movq %r9, 16(%rdi)
    xorq %r9, %r9
    /* Output column 3: accumulate each off-diagonal product once. */
    movq 0(%rsi), %rax
    mulq 24(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 8(%rsi), %rax
    mulq 16(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    addq %rcx, %rcx
    adcq $0, %r10
    addq %r11, %rcx
    adcq $0, %r10
    movq %r10, %r11
    xorl %r10d, %r10d
    movq %rcx, 24(%rdi)
    xorq %rcx, %rcx
    /* Output column 4: accumulate each off-diagonal product once. */
    movq 0(%rsi), %rax
    mulq 32(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 8(%rsi), %rax
    mulq 24(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    addq %r8, %r8
    adcq $0, %r10
    addq %r11, %r8
    adcq $0, %r10
    movq 16(%rsi), %rax
    mulq %rax
    addq %rax, %r8
    adcq %rdx, %r10
    movq %r10, %r11
    movq $0, %r10
    adcq $0, %r10
    movq %r8, 32(%rdi)
    xorq %r8, %r8
    /* Output column 5: accumulate each off-diagonal product once. */
    movq 0(%rsi), %rax
    mulq 40(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 8(%rsi), %rax
    mulq 32(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 16(%rsi), %rax
    mulq 24(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    addq %r9, %r9
    adcq $0, %r10
    addq %r11, %r9
    adcq $0, %r10
    movq %r10, %r11
    xorl %r10d, %r10d
    movq %r9, 40(%rdi)
    xorq %r9, %r9
    /* Output column 6: accumulate each off-diagonal product once. */
    movq 0(%rsi), %rax
    mulq 48(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 8(%rsi), %rax
    mulq 40(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 16(%rsi), %rax
    mulq 32(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    addq %rcx, %rcx
    adcq $0, %r10
    addq %r11, %rcx
    adcq $0, %r10
    movq 24(%rsi), %rax
    mulq %rax
    addq %rax, %rcx
    adcq %rdx, %r10
    movq %r10, %r11
    movq $0, %r10
    adcq $0, %r10
    movq %rcx, 48(%rdi)
    xorq %rcx, %rcx
    /* Output column 7: accumulate each off-diagonal product once. */
    movq 0(%rsi), %rax
    mulq 56(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 8(%rsi), %rax
    mulq 48(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 16(%rsi), %rax
    mulq 40(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 24(%rsi), %rax
    mulq 32(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    addq %r8, %r8
    adcq $0, %r10
    addq %r11, %r8
    adcq $0, %r10
    movq %r10, %r11
    xorl %r10d, %r10d
    movq %r8, 56(%rdi)
    xorq %r8, %r8
    /* Output column 8: accumulate each off-diagonal product once. */
    movq 0(%rsi), %rax
    mulq 64(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 8(%rsi), %rax
    mulq 56(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 16(%rsi), %rax
    mulq 48(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 24(%rsi), %rax
    mulq 40(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    addq %r9, %r9
    adcq $0, %r10
    addq %r11, %r9
    adcq $0, %r10
    movq 32(%rsi), %rax
    mulq %rax
    addq %rax, %r9
    adcq %rdx, %r10
    movq %r10, %r11
    movq $0, %r10
    adcq $0, %r10
    movq %r9, 64(%rdi)
    xorq %r9, %r9
    /* Output column 9: accumulate each off-diagonal product once. */
    movq 0(%rsi), %rax
    mulq 72(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 8(%rsi), %rax
    mulq 64(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 16(%rsi), %rax
    mulq 56(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 24(%rsi), %rax
    mulq 48(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 32(%rsi), %rax
    mulq 40(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    addq %rcx, %rcx
    adcq $0, %r10
    addq %r11, %rcx
    adcq $0, %r10
    movq %r10, %r11
    xorl %r10d, %r10d
    movq %rcx, 72(%rdi)
    xorq %rcx, %rcx
    /* Output column 10: accumulate each off-diagonal product once. */
    movq 0(%rsi), %rax
    mulq 80(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 8(%rsi), %rax
    mulq 72(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 16(%rsi), %rax
    mulq 64(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 24(%rsi), %rax
    mulq 56(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 32(%rsi), %rax
    mulq 48(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    addq %r8, %r8
    adcq $0, %r10
    addq %r11, %r8
    adcq $0, %r10
    movq 40(%rsi), %rax
    mulq %rax
    addq %rax, %r8
    adcq %rdx, %r10
    movq %r10, %r11
    movq $0, %r10
    adcq $0, %r10
    movq %r8, 80(%rdi)
    xorq %r8, %r8
    /* Output column 11: accumulate each off-diagonal product once. */
    movq 0(%rsi), %rax
    mulq 88(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 8(%rsi), %rax
    mulq 80(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 16(%rsi), %rax
    mulq 72(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 24(%rsi), %rax
    mulq 64(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 32(%rsi), %rax
    mulq 56(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 40(%rsi), %rax
    mulq 48(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    addq %r9, %r9
    adcq $0, %r10
    addq %r11, %r9
    adcq $0, %r10
    movq %r10, %r11
    xorl %r10d, %r10d
    movq %r9, 88(%rdi)
    xorq %r9, %r9
    /* Output column 12: accumulate each off-diagonal product once. */
    movq 0(%rsi), %rax
    mulq 96(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 8(%rsi), %rax
    mulq 88(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 16(%rsi), %rax
    mulq 80(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 24(%rsi), %rax
    mulq 72(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 32(%rsi), %rax
    mulq 64(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 40(%rsi), %rax
    mulq 56(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    addq %rcx, %rcx
    adcq $0, %r10
    addq %r11, %rcx
    adcq $0, %r10
    movq 48(%rsi), %rax
    mulq %rax
    addq %rax, %rcx
    adcq %rdx, %r10
    movq %r10, %r11
    movq $0, %r10
    adcq $0, %r10
    movq %rcx, 96(%rdi)
    xorq %rcx, %rcx
    /* Output column 13: accumulate each off-diagonal product once. */
    movq 0(%rsi), %rax
    mulq 104(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 8(%rsi), %rax
    mulq 96(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 16(%rsi), %rax
    mulq 88(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 24(%rsi), %rax
    mulq 80(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 32(%rsi), %rax
    mulq 72(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 40(%rsi), %rax
    mulq 64(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 48(%rsi), %rax
    mulq 56(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    addq %r8, %r8
    adcq $0, %r10
    addq %r11, %r8
    adcq $0, %r10
    movq %r10, %r11
    xorl %r10d, %r10d
    movq %r8, 104(%rdi)
    xorq %r8, %r8
    /* Output column 14: accumulate each off-diagonal product once. */
    movq 0(%rsi), %rax
    mulq 112(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 8(%rsi), %rax
    mulq 104(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 16(%rsi), %rax
    mulq 96(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 24(%rsi), %rax
    mulq 88(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 32(%rsi), %rax
    mulq 80(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 40(%rsi), %rax
    mulq 72(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 48(%rsi), %rax
    mulq 64(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    addq %r9, %r9
    adcq $0, %r10
    addq %r11, %r9
    adcq $0, %r10
    movq 56(%rsi), %rax
    mulq %rax
    addq %rax, %r9
    adcq %rdx, %r10
    movq %r10, %r11
    movq $0, %r10
    adcq $0, %r10
    movq %r9, 112(%rdi)
    xorq %r9, %r9
    /* Output column 15: accumulate each off-diagonal product once. */
    movq 0(%rsi), %rax
    mulq 120(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 8(%rsi), %rax
    mulq 112(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 16(%rsi), %rax
    mulq 104(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 24(%rsi), %rax
    mulq 96(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 32(%rsi), %rax
    mulq 88(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 40(%rsi), %rax
    mulq 80(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 48(%rsi), %rax
    mulq 72(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 56(%rsi), %rax
    mulq 64(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    addq %rcx, %rcx
    adcq $0, %r10
    addq %r11, %rcx
    adcq $0, %r10
    movq %r10, %r11
    xorl %r10d, %r10d
    movq %rcx, 120(%rdi)
    xorq %rcx, %rcx
    /* Output column 16: accumulate each off-diagonal product once. */
    movq 8(%rsi), %rax
    mulq 120(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 16(%rsi), %rax
    mulq 112(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 24(%rsi), %rax
    mulq 104(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 32(%rsi), %rax
    mulq 96(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 40(%rsi), %rax
    mulq 88(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 48(%rsi), %rax
    mulq 80(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 56(%rsi), %rax
    mulq 72(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    addq %r8, %r8
    adcq $0, %r10
    addq %r11, %r8
    adcq $0, %r10
    movq 64(%rsi), %rax
    mulq %rax
    addq %rax, %r8
    adcq %rdx, %r10
    movq %r10, %r11
    movq $0, %r10
    adcq $0, %r10
    movq %r8, 128(%rdi)
    xorq %r8, %r8
    /* Output column 17: accumulate each off-diagonal product once. */
    movq 16(%rsi), %rax
    mulq 120(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 24(%rsi), %rax
    mulq 112(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 32(%rsi), %rax
    mulq 104(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 40(%rsi), %rax
    mulq 96(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 48(%rsi), %rax
    mulq 88(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 56(%rsi), %rax
    mulq 80(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 64(%rsi), %rax
    mulq 72(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    addq %r9, %r9
    adcq $0, %r10
    addq %r11, %r9
    adcq $0, %r10
    movq %r10, %r11
    xorl %r10d, %r10d
    movq %r9, 136(%rdi)
    xorq %r9, %r9
    /* Output column 18: accumulate each off-diagonal product once. */
    movq 24(%rsi), %rax
    mulq 120(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 32(%rsi), %rax
    mulq 112(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 40(%rsi), %rax
    mulq 104(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 48(%rsi), %rax
    mulq 96(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 56(%rsi), %rax
    mulq 88(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 64(%rsi), %rax
    mulq 80(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    addq %rcx, %rcx
    adcq $0, %r10
    addq %r11, %rcx
    adcq $0, %r10
    movq 72(%rsi), %rax
    mulq %rax
    addq %rax, %rcx
    adcq %rdx, %r10
    movq %r10, %r11
    movq $0, %r10
    adcq $0, %r10
    movq %rcx, 144(%rdi)
    xorq %rcx, %rcx
    /* Output column 19: accumulate each off-diagonal product once. */
    movq 32(%rsi), %rax
    mulq 120(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 40(%rsi), %rax
    mulq 112(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 48(%rsi), %rax
    mulq 104(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 56(%rsi), %rax
    mulq 96(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 64(%rsi), %rax
    mulq 88(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 72(%rsi), %rax
    mulq 80(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    addq %r8, %r8
    adcq $0, %r10
    addq %r11, %r8
    adcq $0, %r10
    movq %r10, %r11
    xorl %r10d, %r10d
    movq %r8, 152(%rdi)
    xorq %r8, %r8
    /* Output column 20: accumulate each off-diagonal product once. */
    movq 40(%rsi), %rax
    mulq 120(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 48(%rsi), %rax
    mulq 112(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 56(%rsi), %rax
    mulq 104(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 64(%rsi), %rax
    mulq 96(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 72(%rsi), %rax
    mulq 88(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    addq %r9, %r9
    adcq $0, %r10
    addq %r11, %r9
    adcq $0, %r10
    movq 80(%rsi), %rax
    mulq %rax
    addq %rax, %r9
    adcq %rdx, %r10
    movq %r10, %r11
    movq $0, %r10
    adcq $0, %r10
    movq %r9, 160(%rdi)
    xorq %r9, %r9
    /* Output column 21: accumulate each off-diagonal product once. */
    movq 48(%rsi), %rax
    mulq 120(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 56(%rsi), %rax
    mulq 112(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 64(%rsi), %rax
    mulq 104(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 72(%rsi), %rax
    mulq 96(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 80(%rsi), %rax
    mulq 88(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    addq %rcx, %rcx
    adcq $0, %r10
    addq %r11, %rcx
    adcq $0, %r10
    movq %r10, %r11
    xorl %r10d, %r10d
    movq %rcx, 168(%rdi)
    xorq %rcx, %rcx
    /* Output column 22: accumulate each off-diagonal product once. */
    movq 56(%rsi), %rax
    mulq 120(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 64(%rsi), %rax
    mulq 112(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 72(%rsi), %rax
    mulq 104(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 80(%rsi), %rax
    mulq 96(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    addq %r8, %r8
    adcq $0, %r10
    addq %r11, %r8
    adcq $0, %r10
    movq 88(%rsi), %rax
    mulq %rax
    addq %rax, %r8
    adcq %rdx, %r10
    movq %r10, %r11
    movq $0, %r10
    adcq $0, %r10
    movq %r8, 176(%rdi)
    xorq %r8, %r8
    /* Output column 23: accumulate each off-diagonal product once. */
    movq 64(%rsi), %rax
    mulq 120(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 72(%rsi), %rax
    mulq 112(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 80(%rsi), %rax
    mulq 104(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 88(%rsi), %rax
    mulq 96(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    addq %r9, %r9
    adcq $0, %r10
    addq %r11, %r9
    adcq $0, %r10
    movq %r10, %r11
    xorl %r10d, %r10d
    movq %r9, 184(%rdi)
    xorq %r9, %r9
    /* Output column 24: accumulate each off-diagonal product once. */
    movq 72(%rsi), %rax
    mulq 120(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 80(%rsi), %rax
    mulq 112(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 88(%rsi), %rax
    mulq 104(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    addq %rcx, %rcx
    adcq $0, %r10
    addq %r11, %rcx
    adcq $0, %r10
    movq 96(%rsi), %rax
    mulq %rax
    addq %rax, %rcx
    adcq %rdx, %r10
    movq %r10, %r11
    movq $0, %r10
    adcq $0, %r10
    movq %rcx, 192(%rdi)
    xorq %rcx, %rcx
    /* Output column 25: accumulate each off-diagonal product once. */
    movq 80(%rsi), %rax
    mulq 120(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 88(%rsi), %rax
    mulq 112(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 96(%rsi), %rax
    mulq 104(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    addq %r8, %r8
    adcq $0, %r10
    addq %r11, %r8
    adcq $0, %r10
    movq %r10, %r11
    xorl %r10d, %r10d
    movq %r8, 200(%rdi)
    xorq %r8, %r8
    /* Output column 26: accumulate each off-diagonal product once. */
    movq 88(%rsi), %rax
    mulq 120(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 96(%rsi), %rax
    mulq 112(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    addq %r9, %r9
    adcq $0, %r10
    addq %r11, %r9
    adcq $0, %r10
    movq 104(%rsi), %rax
    mulq %rax
    addq %rax, %r9
    adcq %rdx, %r10
    movq %r10, %r11
    movq $0, %r10
    adcq $0, %r10
    movq %r9, 208(%rdi)
    xorq %r9, %r9
    /* Output column 27: accumulate each off-diagonal product once. */
    movq 96(%rsi), %rax
    mulq 120(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 104(%rsi), %rax
    mulq 112(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    addq %rcx, %rcx
    adcq $0, %r10
    addq %r11, %rcx
    adcq $0, %r10
    movq %r10, %r11
    xorl %r10d, %r10d
    movq %rcx, 216(%rdi)
    xorq %rcx, %rcx
    /* Output column 28: accumulate each off-diagonal product once. */
    movq 104(%rsi), %rax
    mulq 120(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    addq %r8, %r8
    adcq $0, %r10
    addq %r11, %r8
    adcq $0, %r10
    movq 112(%rsi), %rax
    mulq %rax
    addq %rax, %r8
    adcq %rdx, %r10
    movq %r10, %r11
    movq $0, %r10
    adcq $0, %r10
    movq %r8, 224(%rdi)
    xorq %r8, %r8
    /* Output column 29: accumulate each off-diagonal product once. */
    movq 112(%rsi), %rax
    mulq 120(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    addq %r9, %r9
    adcq $0, %r10
    addq %r11, %r9
    adcq $0, %r10
    movq %r10, %r11
    xorl %r10d, %r10d
    movq %r9, 232(%rdi)
    xorq %r9, %r9
    /* Output column 30: accumulate each off-diagonal product once. */
    addq %rcx, %rcx
    adcq $0, %r10
    addq %r11, %rcx
    adcq $0, %r10
    movq 120(%rsi), %rax
    mulq %rax
    addq %rax, %rcx
    adcq %rdx, %r10
    movq %r10, %r11
    movq $0, %r10
    adcq $0, %r10
    movq %rcx, 240(%rdi)
    movq %r11, 248(%rdi)
    movq %r11, %rax
    ret
    .cfi_endproc
.size .Lsquare_fixed_16, .-.Lsquare_fixed_16

.p2align 6
.type .Lsquare_fixed_17, @function
.Lsquare_fixed_17:
    .cfi_startproc
    endbr64
    xorl %ecx, %ecx
    xorl %r8d, %r8d
    xorl %r9d, %r9d
    xorl %r10d, %r10d
    movq (%rsi), %rax
    mulq %rax
    movq %rax, (%rdi)
    movq %rdx, %r11
    /* Output column 1: accumulate each off-diagonal product once. */
    movq 0(%rsi), %rax
    mulq 8(%rsi)
    movq %rax, %r8
    movq %rdx, %r9
    addq %r8, %r8
    adcq $0, %r10
    addq %r11, %r8
    adcq $0, %r10
    movq %r10, %r11
    xorl %r10d, %r10d
    movq %r8, 8(%rdi)
    xorq %r8, %r8
    /* Output column 2: accumulate each off-diagonal product once. */
    movq 0(%rsi), %rax
    mulq 16(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    addq %r9, %r9
    adcq $0, %r10
    addq %r11, %r9
    adcq $0, %r10
    movq 8(%rsi), %rax
    mulq %rax
    addq %rax, %r9
    adcq %rdx, %r10
    movq %r10, %r11
    movq $0, %r10
    adcq $0, %r10
    movq %r9, 16(%rdi)
    xorq %r9, %r9
    /* Output column 3: accumulate each off-diagonal product once. */
    movq 0(%rsi), %rax
    mulq 24(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 8(%rsi), %rax
    mulq 16(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    addq %rcx, %rcx
    adcq $0, %r10
    addq %r11, %rcx
    adcq $0, %r10
    movq %r10, %r11
    xorl %r10d, %r10d
    movq %rcx, 24(%rdi)
    xorq %rcx, %rcx
    /* Output column 4: accumulate each off-diagonal product once. */
    movq 0(%rsi), %rax
    mulq 32(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 8(%rsi), %rax
    mulq 24(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    addq %r8, %r8
    adcq $0, %r10
    addq %r11, %r8
    adcq $0, %r10
    movq 16(%rsi), %rax
    mulq %rax
    addq %rax, %r8
    adcq %rdx, %r10
    movq %r10, %r11
    movq $0, %r10
    adcq $0, %r10
    movq %r8, 32(%rdi)
    xorq %r8, %r8
    /* Output column 5: accumulate each off-diagonal product once. */
    movq 0(%rsi), %rax
    mulq 40(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 8(%rsi), %rax
    mulq 32(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 16(%rsi), %rax
    mulq 24(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    addq %r9, %r9
    adcq $0, %r10
    addq %r11, %r9
    adcq $0, %r10
    movq %r10, %r11
    xorl %r10d, %r10d
    movq %r9, 40(%rdi)
    xorq %r9, %r9
    /* Output column 6: accumulate each off-diagonal product once. */
    movq 0(%rsi), %rax
    mulq 48(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 8(%rsi), %rax
    mulq 40(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 16(%rsi), %rax
    mulq 32(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    addq %rcx, %rcx
    adcq $0, %r10
    addq %r11, %rcx
    adcq $0, %r10
    movq 24(%rsi), %rax
    mulq %rax
    addq %rax, %rcx
    adcq %rdx, %r10
    movq %r10, %r11
    movq $0, %r10
    adcq $0, %r10
    movq %rcx, 48(%rdi)
    xorq %rcx, %rcx
    /* Output column 7: accumulate each off-diagonal product once. */
    movq 0(%rsi), %rax
    mulq 56(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 8(%rsi), %rax
    mulq 48(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 16(%rsi), %rax
    mulq 40(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 24(%rsi), %rax
    mulq 32(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    addq %r8, %r8
    adcq $0, %r10
    addq %r11, %r8
    adcq $0, %r10
    movq %r10, %r11
    xorl %r10d, %r10d
    movq %r8, 56(%rdi)
    xorq %r8, %r8
    /* Output column 8: accumulate each off-diagonal product once. */
    movq 0(%rsi), %rax
    mulq 64(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 8(%rsi), %rax
    mulq 56(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 16(%rsi), %rax
    mulq 48(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 24(%rsi), %rax
    mulq 40(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    addq %r9, %r9
    adcq $0, %r10
    addq %r11, %r9
    adcq $0, %r10
    movq 32(%rsi), %rax
    mulq %rax
    addq %rax, %r9
    adcq %rdx, %r10
    movq %r10, %r11
    movq $0, %r10
    adcq $0, %r10
    movq %r9, 64(%rdi)
    xorq %r9, %r9
    /* Output column 9: accumulate each off-diagonal product once. */
    movq 0(%rsi), %rax
    mulq 72(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 8(%rsi), %rax
    mulq 64(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 16(%rsi), %rax
    mulq 56(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 24(%rsi), %rax
    mulq 48(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 32(%rsi), %rax
    mulq 40(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    addq %rcx, %rcx
    adcq $0, %r10
    addq %r11, %rcx
    adcq $0, %r10
    movq %r10, %r11
    xorl %r10d, %r10d
    movq %rcx, 72(%rdi)
    xorq %rcx, %rcx
    /* Output column 10: accumulate each off-diagonal product once. */
    movq 0(%rsi), %rax
    mulq 80(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 8(%rsi), %rax
    mulq 72(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 16(%rsi), %rax
    mulq 64(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 24(%rsi), %rax
    mulq 56(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 32(%rsi), %rax
    mulq 48(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    addq %r8, %r8
    adcq $0, %r10
    addq %r11, %r8
    adcq $0, %r10
    movq 40(%rsi), %rax
    mulq %rax
    addq %rax, %r8
    adcq %rdx, %r10
    movq %r10, %r11
    movq $0, %r10
    adcq $0, %r10
    movq %r8, 80(%rdi)
    xorq %r8, %r8
    /* Output column 11: accumulate each off-diagonal product once. */
    movq 0(%rsi), %rax
    mulq 88(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 8(%rsi), %rax
    mulq 80(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 16(%rsi), %rax
    mulq 72(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 24(%rsi), %rax
    mulq 64(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 32(%rsi), %rax
    mulq 56(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 40(%rsi), %rax
    mulq 48(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    addq %r9, %r9
    adcq $0, %r10
    addq %r11, %r9
    adcq $0, %r10
    movq %r10, %r11
    xorl %r10d, %r10d
    movq %r9, 88(%rdi)
    xorq %r9, %r9
    /* Output column 12: accumulate each off-diagonal product once. */
    movq 0(%rsi), %rax
    mulq 96(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 8(%rsi), %rax
    mulq 88(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 16(%rsi), %rax
    mulq 80(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 24(%rsi), %rax
    mulq 72(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 32(%rsi), %rax
    mulq 64(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 40(%rsi), %rax
    mulq 56(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    addq %rcx, %rcx
    adcq $0, %r10
    addq %r11, %rcx
    adcq $0, %r10
    movq 48(%rsi), %rax
    mulq %rax
    addq %rax, %rcx
    adcq %rdx, %r10
    movq %r10, %r11
    movq $0, %r10
    adcq $0, %r10
    movq %rcx, 96(%rdi)
    xorq %rcx, %rcx
    /* Output column 13: accumulate each off-diagonal product once. */
    movq 0(%rsi), %rax
    mulq 104(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 8(%rsi), %rax
    mulq 96(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 16(%rsi), %rax
    mulq 88(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 24(%rsi), %rax
    mulq 80(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 32(%rsi), %rax
    mulq 72(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 40(%rsi), %rax
    mulq 64(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 48(%rsi), %rax
    mulq 56(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    addq %r8, %r8
    adcq $0, %r10
    addq %r11, %r8
    adcq $0, %r10
    movq %r10, %r11
    xorl %r10d, %r10d
    movq %r8, 104(%rdi)
    xorq %r8, %r8
    /* Output column 14: accumulate each off-diagonal product once. */
    movq 0(%rsi), %rax
    mulq 112(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 8(%rsi), %rax
    mulq 104(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 16(%rsi), %rax
    mulq 96(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 24(%rsi), %rax
    mulq 88(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 32(%rsi), %rax
    mulq 80(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 40(%rsi), %rax
    mulq 72(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 48(%rsi), %rax
    mulq 64(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    addq %r9, %r9
    adcq $0, %r10
    addq %r11, %r9
    adcq $0, %r10
    movq 56(%rsi), %rax
    mulq %rax
    addq %rax, %r9
    adcq %rdx, %r10
    movq %r10, %r11
    movq $0, %r10
    adcq $0, %r10
    movq %r9, 112(%rdi)
    xorq %r9, %r9
    /* Output column 15: accumulate each off-diagonal product once. */
    movq 0(%rsi), %rax
    mulq 120(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 8(%rsi), %rax
    mulq 112(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 16(%rsi), %rax
    mulq 104(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 24(%rsi), %rax
    mulq 96(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 32(%rsi), %rax
    mulq 88(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 40(%rsi), %rax
    mulq 80(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 48(%rsi), %rax
    mulq 72(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 56(%rsi), %rax
    mulq 64(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    addq %rcx, %rcx
    adcq $0, %r10
    addq %r11, %rcx
    adcq $0, %r10
    movq %r10, %r11
    xorl %r10d, %r10d
    movq %rcx, 120(%rdi)
    xorq %rcx, %rcx
    /* Output column 16: accumulate each off-diagonal product once. */
    movq 0(%rsi), %rax
    mulq 128(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 8(%rsi), %rax
    mulq 120(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 16(%rsi), %rax
    mulq 112(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 24(%rsi), %rax
    mulq 104(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 32(%rsi), %rax
    mulq 96(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 40(%rsi), %rax
    mulq 88(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 48(%rsi), %rax
    mulq 80(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 56(%rsi), %rax
    mulq 72(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    addq %r8, %r8
    adcq $0, %r10
    addq %r11, %r8
    adcq $0, %r10
    movq 64(%rsi), %rax
    mulq %rax
    addq %rax, %r8
    adcq %rdx, %r10
    movq %r10, %r11
    movq $0, %r10
    adcq $0, %r10
    movq %r8, 128(%rdi)
    xorq %r8, %r8
    /* Output column 17: accumulate each off-diagonal product once. */
    movq 8(%rsi), %rax
    mulq 128(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 16(%rsi), %rax
    mulq 120(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 24(%rsi), %rax
    mulq 112(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 32(%rsi), %rax
    mulq 104(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 40(%rsi), %rax
    mulq 96(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 48(%rsi), %rax
    mulq 88(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 56(%rsi), %rax
    mulq 80(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 64(%rsi), %rax
    mulq 72(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    addq %r9, %r9
    adcq $0, %r10
    addq %r11, %r9
    adcq $0, %r10
    movq %r10, %r11
    xorl %r10d, %r10d
    movq %r9, 136(%rdi)
    xorq %r9, %r9
    /* Output column 18: accumulate each off-diagonal product once. */
    movq 16(%rsi), %rax
    mulq 128(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 24(%rsi), %rax
    mulq 120(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 32(%rsi), %rax
    mulq 112(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 40(%rsi), %rax
    mulq 104(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 48(%rsi), %rax
    mulq 96(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 56(%rsi), %rax
    mulq 88(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 64(%rsi), %rax
    mulq 80(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    addq %rcx, %rcx
    adcq $0, %r10
    addq %r11, %rcx
    adcq $0, %r10
    movq 72(%rsi), %rax
    mulq %rax
    addq %rax, %rcx
    adcq %rdx, %r10
    movq %r10, %r11
    movq $0, %r10
    adcq $0, %r10
    movq %rcx, 144(%rdi)
    xorq %rcx, %rcx
    /* Output column 19: accumulate each off-diagonal product once. */
    movq 24(%rsi), %rax
    mulq 128(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 32(%rsi), %rax
    mulq 120(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 40(%rsi), %rax
    mulq 112(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 48(%rsi), %rax
    mulq 104(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 56(%rsi), %rax
    mulq 96(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 64(%rsi), %rax
    mulq 88(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 72(%rsi), %rax
    mulq 80(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    addq %r8, %r8
    adcq $0, %r10
    addq %r11, %r8
    adcq $0, %r10
    movq %r10, %r11
    xorl %r10d, %r10d
    movq %r8, 152(%rdi)
    xorq %r8, %r8
    /* Output column 20: accumulate each off-diagonal product once. */
    movq 32(%rsi), %rax
    mulq 128(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 40(%rsi), %rax
    mulq 120(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 48(%rsi), %rax
    mulq 112(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 56(%rsi), %rax
    mulq 104(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 64(%rsi), %rax
    mulq 96(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 72(%rsi), %rax
    mulq 88(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    addq %r9, %r9
    adcq $0, %r10
    addq %r11, %r9
    adcq $0, %r10
    movq 80(%rsi), %rax
    mulq %rax
    addq %rax, %r9
    adcq %rdx, %r10
    movq %r10, %r11
    movq $0, %r10
    adcq $0, %r10
    movq %r9, 160(%rdi)
    xorq %r9, %r9
    /* Output column 21: accumulate each off-diagonal product once. */
    movq 40(%rsi), %rax
    mulq 128(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 48(%rsi), %rax
    mulq 120(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 56(%rsi), %rax
    mulq 112(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 64(%rsi), %rax
    mulq 104(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 72(%rsi), %rax
    mulq 96(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 80(%rsi), %rax
    mulq 88(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    addq %rcx, %rcx
    adcq $0, %r10
    addq %r11, %rcx
    adcq $0, %r10
    movq %r10, %r11
    xorl %r10d, %r10d
    movq %rcx, 168(%rdi)
    xorq %rcx, %rcx
    /* Output column 22: accumulate each off-diagonal product once. */
    movq 48(%rsi), %rax
    mulq 128(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 56(%rsi), %rax
    mulq 120(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 64(%rsi), %rax
    mulq 112(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 72(%rsi), %rax
    mulq 104(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 80(%rsi), %rax
    mulq 96(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    addq %r8, %r8
    adcq $0, %r10
    addq %r11, %r8
    adcq $0, %r10
    movq 88(%rsi), %rax
    mulq %rax
    addq %rax, %r8
    adcq %rdx, %r10
    movq %r10, %r11
    movq $0, %r10
    adcq $0, %r10
    movq %r8, 176(%rdi)
    xorq %r8, %r8
    /* Output column 23: accumulate each off-diagonal product once. */
    movq 56(%rsi), %rax
    mulq 128(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 64(%rsi), %rax
    mulq 120(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 72(%rsi), %rax
    mulq 112(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 80(%rsi), %rax
    mulq 104(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 88(%rsi), %rax
    mulq 96(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    addq %r9, %r9
    adcq $0, %r10
    addq %r11, %r9
    adcq $0, %r10
    movq %r10, %r11
    xorl %r10d, %r10d
    movq %r9, 184(%rdi)
    xorq %r9, %r9
    /* Output column 24: accumulate each off-diagonal product once. */
    movq 64(%rsi), %rax
    mulq 128(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 72(%rsi), %rax
    mulq 120(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 80(%rsi), %rax
    mulq 112(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 88(%rsi), %rax
    mulq 104(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    addq %rcx, %rcx
    adcq $0, %r10
    addq %r11, %rcx
    adcq $0, %r10
    movq 96(%rsi), %rax
    mulq %rax
    addq %rax, %rcx
    adcq %rdx, %r10
    movq %r10, %r11
    movq $0, %r10
    adcq $0, %r10
    movq %rcx, 192(%rdi)
    xorq %rcx, %rcx
    /* Output column 25: accumulate each off-diagonal product once. */
    movq 72(%rsi), %rax
    mulq 128(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 80(%rsi), %rax
    mulq 120(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 88(%rsi), %rax
    mulq 112(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 96(%rsi), %rax
    mulq 104(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    addq %r8, %r8
    adcq $0, %r10
    addq %r11, %r8
    adcq $0, %r10
    movq %r10, %r11
    xorl %r10d, %r10d
    movq %r8, 200(%rdi)
    xorq %r8, %r8
    /* Output column 26: accumulate each off-diagonal product once. */
    movq 80(%rsi), %rax
    mulq 128(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 88(%rsi), %rax
    mulq 120(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 96(%rsi), %rax
    mulq 112(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    addq %r9, %r9
    adcq $0, %r10
    addq %r11, %r9
    adcq $0, %r10
    movq 104(%rsi), %rax
    mulq %rax
    addq %rax, %r9
    adcq %rdx, %r10
    movq %r10, %r11
    movq $0, %r10
    adcq $0, %r10
    movq %r9, 208(%rdi)
    xorq %r9, %r9
    /* Output column 27: accumulate each off-diagonal product once. */
    movq 88(%rsi), %rax
    mulq 128(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 96(%rsi), %rax
    mulq 120(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 104(%rsi), %rax
    mulq 112(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    addq %rcx, %rcx
    adcq $0, %r10
    addq %r11, %rcx
    adcq $0, %r10
    movq %r10, %r11
    xorl %r10d, %r10d
    movq %rcx, 216(%rdi)
    xorq %rcx, %rcx
    /* Output column 28: accumulate each off-diagonal product once. */
    movq 96(%rsi), %rax
    mulq 128(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 104(%rsi), %rax
    mulq 120(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    addq %r8, %r8
    adcq $0, %r10
    addq %r11, %r8
    adcq $0, %r10
    movq 112(%rsi), %rax
    mulq %rax
    addq %rax, %r8
    adcq %rdx, %r10
    movq %r10, %r11
    movq $0, %r10
    adcq $0, %r10
    movq %r8, 224(%rdi)
    xorq %r8, %r8
    /* Output column 29: accumulate each off-diagonal product once. */
    movq 104(%rsi), %rax
    mulq 128(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 112(%rsi), %rax
    mulq 120(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    addq %r9, %r9
    adcq $0, %r10
    addq %r11, %r9
    adcq $0, %r10
    movq %r10, %r11
    xorl %r10d, %r10d
    movq %r9, 232(%rdi)
    xorq %r9, %r9
    /* Output column 30: accumulate each off-diagonal product once. */
    movq 112(%rsi), %rax
    mulq 128(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    addq %rcx, %rcx
    adcq $0, %r10
    addq %r11, %rcx
    adcq $0, %r10
    movq 120(%rsi), %rax
    mulq %rax
    addq %rax, %rcx
    adcq %rdx, %r10
    movq %r10, %r11
    movq $0, %r10
    adcq $0, %r10
    movq %rcx, 240(%rdi)
    xorq %rcx, %rcx
    /* Output column 31: accumulate each off-diagonal product once. */
    movq 120(%rsi), %rax
    mulq 128(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    addq %r8, %r8
    adcq $0, %r10
    addq %r11, %r8
    adcq $0, %r10
    movq %r10, %r11
    xorl %r10d, %r10d
    movq %r8, 248(%rdi)
    xorq %r8, %r8
    /* Output column 32: accumulate each off-diagonal product once. */
    addq %r9, %r9
    adcq $0, %r10
    addq %r11, %r9
    adcq $0, %r10
    movq 128(%rsi), %rax
    mulq %rax
    addq %rax, %r9
    adcq %rdx, %r10
    movq %r10, %r11
    movq $0, %r10
    adcq $0, %r10
    movq %r9, 256(%rdi)
    movq %r11, 264(%rdi)
    movq %r11, %rax
    ret
    .cfi_endproc
.size .Lsquare_fixed_17, .-.Lsquare_fixed_17

/* Nine-word products join independent four-/five-term partial diagonals.
 * Output is disjoint; the bounded sums need three words each. */
.p2align 6
.type .Lmul_fixed_nine_nine, @function
.Lmul_fixed_nine_nine:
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
    movq %rcx, %rbp
    movq 0(%rbp), %r8
    movq 8(%rbp), %r9
    movq 16(%rbp), %r10
    movq 24(%rbp), %r11
    xorl %r13d, %r13d
    movq 0(%rsi), %rax
    mulq %r8
    movq %rax, %rcx
    movq %rdx, %r12
    movq %rcx, 0(%rdi)
    xorq %rcx, %rcx
    movq 8(%rsi), %rax
    mulq %r8
    addq %rax, %r12
    adcq %rdx, %r13
    adcq $0, %rcx
    movq 0(%rsi), %rax
    mulq %r9
    addq %rax, %r12
    adcq %rdx, %r13
    adcq $0, %rcx
    movq %r12, 8(%rdi)
    xorq %r12, %r12
    movq 16(%rsi), %rax
    mulq %r8
    addq %rax, %r13
    adcq %rdx, %rcx
    adcq $0, %r12
    movq 8(%rsi), %rax
    mulq %r9
    addq %rax, %r13
    adcq %rdx, %rcx
    adcq $0, %r12
    movq 0(%rsi), %rax
    mulq %r10
    addq %rax, %r13
    adcq %rdx, %rcx
    adcq $0, %r12
    movq %r13, 16(%rdi)
    xorq %r13, %r13
    movq 24(%rsi), %rax
    mulq %r8
    addq %rax, %rcx
    adcq %rdx, %r12
    adcq $0, %r13
    movq 16(%rsi), %rax
    mulq %r9
    addq %rax, %rcx
    adcq %rdx, %r12
    adcq $0, %r13
    movq 8(%rsi), %rax
    mulq %r10
    addq %rax, %rcx
    adcq %rdx, %r12
    adcq $0, %r13
    movq 0(%rsi), %rax
    mulq %r11
    addq %rax, %rcx
    adcq %rdx, %r12
    adcq $0, %r13
    movq %rcx, 24(%rdi)
    xorq %rcx, %rcx
    xorl %r15d, %r15d
    movq 32(%rsi), %rax
    mulq %r8
    addq %rax, %r12
    adcq %rdx, %r13
    adcq $0, %rcx
    movq 0(%rsi), %rax
    mulq 32(%rbp)
    movq %rax, %rbx
    movq %rdx, %r14
    movq 24(%rsi), %rax
    mulq %r9
    addq %rax, %r12
    adcq %rdx, %r13
    adcq $0, %rcx
    movq 16(%rsi), %rax
    mulq %r10
    addq %rax, %r12
    adcq %rdx, %r13
    adcq $0, %rcx
    movq 8(%rsi), %rax
    mulq %r11
    addq %rax, %r12
    adcq %rdx, %r13
    adcq $0, %rcx
    addq %rbx, %r12
    adcq %r14, %r13
    adcq %r15, %rcx
    movq %r12, 32(%rdi)
    xorq %r12, %r12
    xorl %r15d, %r15d
    movq 40(%rsi), %rax
    mulq %r8
    addq %rax, %r13
    adcq %rdx, %rcx
    adcq $0, %r12
    movq 8(%rsi), %rax
    mulq 32(%rbp)
    movq %rax, %rbx
    movq %rdx, %r14
    movq 32(%rsi), %rax
    mulq %r9
    addq %rax, %r13
    adcq %rdx, %rcx
    adcq $0, %r12
    movq 0(%rsi), %rax
    mulq 40(%rbp)
    addq %rax, %rbx
    adcq %rdx, %r14
    adcq $0, %r15
    movq 24(%rsi), %rax
    mulq %r10
    addq %rax, %r13
    adcq %rdx, %rcx
    adcq $0, %r12
    movq 16(%rsi), %rax
    mulq %r11
    addq %rax, %r13
    adcq %rdx, %rcx
    adcq $0, %r12
    addq %rbx, %r13
    adcq %r14, %rcx
    adcq %r15, %r12
    movq %r13, 40(%rdi)
    xorq %r13, %r13
    xorl %r15d, %r15d
    movq 48(%rsi), %rax
    mulq %r8
    addq %rax, %rcx
    adcq %rdx, %r12
    adcq $0, %r13
    movq 16(%rsi), %rax
    mulq 32(%rbp)
    movq %rax, %rbx
    movq %rdx, %r14
    movq 40(%rsi), %rax
    mulq %r9
    addq %rax, %rcx
    adcq %rdx, %r12
    adcq $0, %r13
    movq 8(%rsi), %rax
    mulq 40(%rbp)
    addq %rax, %rbx
    adcq %rdx, %r14
    adcq $0, %r15
    movq 32(%rsi), %rax
    mulq %r10
    addq %rax, %rcx
    adcq %rdx, %r12
    adcq $0, %r13
    movq 0(%rsi), %rax
    mulq 48(%rbp)
    addq %rax, %rbx
    adcq %rdx, %r14
    adcq $0, %r15
    movq 24(%rsi), %rax
    mulq %r11
    addq %rax, %rcx
    adcq %rdx, %r12
    adcq $0, %r13
    addq %rbx, %rcx
    adcq %r14, %r12
    adcq %r15, %r13
    movq %rcx, 48(%rdi)
    xorq %rcx, %rcx
    xorl %r15d, %r15d
    movq 56(%rsi), %rax
    mulq %r8
    addq %rax, %r12
    adcq %rdx, %r13
    adcq $0, %rcx
    movq 24(%rsi), %rax
    mulq 32(%rbp)
    movq %rax, %rbx
    movq %rdx, %r14
    movq 48(%rsi), %rax
    mulq %r9
    addq %rax, %r12
    adcq %rdx, %r13
    adcq $0, %rcx
    movq 16(%rsi), %rax
    mulq 40(%rbp)
    addq %rax, %rbx
    adcq %rdx, %r14
    adcq $0, %r15
    movq 40(%rsi), %rax
    mulq %r10
    addq %rax, %r12
    adcq %rdx, %r13
    adcq $0, %rcx
    movq 8(%rsi), %rax
    mulq 48(%rbp)
    addq %rax, %rbx
    adcq %rdx, %r14
    adcq $0, %r15
    movq 32(%rsi), %rax
    mulq %r11
    addq %rax, %r12
    adcq %rdx, %r13
    adcq $0, %rcx
    movq 0(%rsi), %rax
    mulq 56(%rbp)
    addq %rax, %rbx
    adcq %rdx, %r14
    adcq $0, %r15
    addq %rbx, %r12
    adcq %r14, %r13
    adcq %r15, %rcx
    movq %r12, 56(%rdi)
    xorq %r12, %r12
    xorl %r15d, %r15d
    movq 64(%rsi), %rax
    mulq %r8
    addq %rax, %r13
    adcq %rdx, %rcx
    adcq $0, %r12
    movq 32(%rsi), %rax
    mulq 32(%rbp)
    movq %rax, %rbx
    movq %rdx, %r14
    movq 56(%rsi), %rax
    mulq %r9
    addq %rax, %r13
    adcq %rdx, %rcx
    adcq $0, %r12
    movq 24(%rsi), %rax
    mulq 40(%rbp)
    addq %rax, %rbx
    adcq %rdx, %r14
    adcq $0, %r15
    movq 48(%rsi), %rax
    mulq %r10
    addq %rax, %r13
    adcq %rdx, %rcx
    adcq $0, %r12
    movq 16(%rsi), %rax
    mulq 48(%rbp)
    addq %rax, %rbx
    adcq %rdx, %r14
    adcq $0, %r15
    movq 40(%rsi), %rax
    mulq %r11
    addq %rax, %r13
    adcq %rdx, %rcx
    adcq $0, %r12
    movq 8(%rsi), %rax
    mulq 56(%rbp)
    addq %rax, %rbx
    adcq %rdx, %r14
    adcq $0, %r15
    movq 0(%rsi), %rax
    mulq 64(%rbp)
    addq %rax, %rbx
    adcq %rdx, %r14
    adcq $0, %r15
    addq %rbx, %r13
    adcq %r14, %rcx
    adcq %r15, %r12
    movq %r13, 64(%rdi)
    xorq %r13, %r13
    xorl %r15d, %r15d
    movq 64(%rsi), %rax
    mulq %r9
    addq %rax, %rcx
    adcq %rdx, %r12
    adcq $0, %r13
    movq 40(%rsi), %rax
    mulq 32(%rbp)
    movq %rax, %rbx
    movq %rdx, %r14
    movq 56(%rsi), %rax
    mulq %r10
    addq %rax, %rcx
    adcq %rdx, %r12
    adcq $0, %r13
    movq 32(%rsi), %rax
    mulq 40(%rbp)
    addq %rax, %rbx
    adcq %rdx, %r14
    adcq $0, %r15
    movq 48(%rsi), %rax
    mulq %r11
    addq %rax, %rcx
    adcq %rdx, %r12
    adcq $0, %r13
    movq 24(%rsi), %rax
    mulq 48(%rbp)
    addq %rax, %rbx
    adcq %rdx, %r14
    adcq $0, %r15
    movq 16(%rsi), %rax
    mulq 56(%rbp)
    addq %rax, %rbx
    adcq %rdx, %r14
    adcq $0, %r15
    movq 8(%rsi), %rax
    mulq 64(%rbp)
    addq %rax, %rbx
    adcq %rdx, %r14
    adcq $0, %r15
    addq %rbx, %rcx
    adcq %r14, %r12
    adcq %r15, %r13
    movq %rcx, 72(%rdi)
    xorq %rcx, %rcx
    xorl %r15d, %r15d
    movq 64(%rsi), %rax
    mulq %r10
    addq %rax, %r12
    adcq %rdx, %r13
    adcq $0, %rcx
    movq 48(%rsi), %rax
    mulq 32(%rbp)
    movq %rax, %rbx
    movq %rdx, %r14
    movq 56(%rsi), %rax
    mulq %r11
    addq %rax, %r12
    adcq %rdx, %r13
    adcq $0, %rcx
    movq 40(%rsi), %rax
    mulq 40(%rbp)
    addq %rax, %rbx
    adcq %rdx, %r14
    adcq $0, %r15
    movq 32(%rsi), %rax
    mulq 48(%rbp)
    addq %rax, %rbx
    adcq %rdx, %r14
    adcq $0, %r15
    movq 24(%rsi), %rax
    mulq 56(%rbp)
    addq %rax, %rbx
    adcq %rdx, %r14
    adcq $0, %r15
    movq 16(%rsi), %rax
    mulq 64(%rbp)
    addq %rax, %rbx
    adcq %rdx, %r14
    adcq $0, %r15
    addq %rbx, %r12
    adcq %r14, %r13
    adcq %r15, %rcx
    movq %r12, 80(%rdi)
    xorq %r12, %r12
    xorl %r15d, %r15d
    movq 64(%rsi), %rax
    mulq %r11
    addq %rax, %r13
    adcq %rdx, %rcx
    adcq $0, %r12
    movq 56(%rsi), %rax
    mulq 32(%rbp)
    movq %rax, %rbx
    movq %rdx, %r14
    movq 48(%rsi), %rax
    mulq 40(%rbp)
    addq %rax, %rbx
    adcq %rdx, %r14
    adcq $0, %r15
    movq 40(%rsi), %rax
    mulq 48(%rbp)
    addq %rax, %rbx
    adcq %rdx, %r14
    adcq $0, %r15
    movq 32(%rsi), %rax
    mulq 56(%rbp)
    addq %rax, %rbx
    adcq %rdx, %r14
    adcq $0, %r15
    movq 24(%rsi), %rax
    mulq 64(%rbp)
    addq %rax, %rbx
    adcq %rdx, %r14
    adcq $0, %r15
    addq %rbx, %r13
    adcq %r14, %rcx
    adcq %r15, %r12
    movq %r13, 88(%rdi)
    xorq %r13, %r13
    xorl %r15d, %r15d
    movq 64(%rsi), %rax
    mulq 32(%rbp)
    movq %rax, %rbx
    movq %rdx, %r14
    movq 56(%rsi), %rax
    mulq 40(%rbp)
    addq %rax, %rbx
    adcq %rdx, %r14
    adcq $0, %r15
    movq 48(%rsi), %rax
    mulq 48(%rbp)
    addq %rax, %rbx
    adcq %rdx, %r14
    adcq $0, %r15
    movq 40(%rsi), %rax
    mulq 56(%rbp)
    addq %rax, %rbx
    adcq %rdx, %r14
    adcq $0, %r15
    movq 32(%rsi), %rax
    mulq 64(%rbp)
    addq %rax, %rbx
    adcq %rdx, %r14
    adcq $0, %r15
    addq %rbx, %rcx
    adcq %r14, %r12
    adcq %r15, %r13
    movq %rcx, 96(%rdi)
    xorq %rcx, %rcx
    xorl %r15d, %r15d
    movq 64(%rsi), %rax
    mulq 40(%rbp)
    movq %rax, %rbx
    movq %rdx, %r14
    movq 56(%rsi), %rax
    mulq 48(%rbp)
    addq %rax, %rbx
    adcq %rdx, %r14
    adcq $0, %r15
    movq 48(%rsi), %rax
    mulq 56(%rbp)
    addq %rax, %rbx
    adcq %rdx, %r14
    adcq $0, %r15
    movq 40(%rsi), %rax
    mulq 64(%rbp)
    addq %rax, %rbx
    adcq %rdx, %r14
    adcq $0, %r15
    addq %rbx, %r12
    adcq %r14, %r13
    adcq %r15, %rcx
    movq %r12, 104(%rdi)
    xorq %r12, %r12
    xorl %r15d, %r15d
    movq 64(%rsi), %rax
    mulq 48(%rbp)
    movq %rax, %rbx
    movq %rdx, %r14
    movq 56(%rsi), %rax
    mulq 56(%rbp)
    addq %rax, %rbx
    adcq %rdx, %r14
    adcq $0, %r15
    movq 48(%rsi), %rax
    mulq 64(%rbp)
    addq %rax, %rbx
    adcq %rdx, %r14
    adcq $0, %r15
    addq %rbx, %r13
    adcq %r14, %rcx
    adcq %r15, %r12
    movq %r13, 112(%rdi)
    xorq %r13, %r13
    xorl %r15d, %r15d
    movq 64(%rsi), %rax
    mulq 56(%rbp)
    movq %rax, %rbx
    movq %rdx, %r14
    movq 56(%rsi), %rax
    mulq 64(%rbp)
    addq %rax, %rbx
    adcq %rdx, %r14
    adcq $0, %r15
    addq %rbx, %rcx
    adcq %r14, %r12
    adcq %r15, %r13
    movq %rcx, 120(%rdi)
    xorq %rcx, %rcx
    xorl %r15d, %r15d
    movq 64(%rsi), %rax
    mulq 64(%rbp)
    movq %rax, %rbx
    movq %rdx, %r14
    addq %rbx, %r12
    adcq %r14, %r13
    adcq %r15, %rcx
    movq %r12, 128(%rdi)
    movq %r13, 136(%rdi)
    movq %r13, %rax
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
    .cfi_endproc
.size .Lmul_fixed_nine_nine, .-.Lmul_fixed_nine_nine

/* Eighteen-word disjoint square with explicit off-diagonal and fused diagonal columns. */
.p2align 6
.type .Lsquare_fixed_18, @function
.Lsquare_fixed_18:
    .cfi_startproc
    endbr64
    xorl %ecx, %ecx
    xorl %r8d, %r8d
    xorl %r9d, %r9d
    xorl %r10d, %r10d
    movq (%rsi), %rax
    mulq %rax
    movq %rax, (%rdi)
    movq %rdx, %r11
    /* Output column 1: accumulate each off-diagonal product once. */
    movq 0(%rsi), %rax
    mulq 8(%rsi)
    movq %rax, %r8
    movq %rdx, %r9
    addq %r8, %r8
    adcq $0, %r10
    addq %r11, %r8
    adcq $0, %r10
    movq %r10, %r11
    xorl %r10d, %r10d
    movq %r8, 8(%rdi)
    xorq %r8, %r8
    /* Output column 2: accumulate each off-diagonal product once. */
    movq 0(%rsi), %rax
    mulq 16(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    addq %r9, %r9
    adcq $0, %r10
    addq %r11, %r9
    adcq $0, %r10
    movq 8(%rsi), %rax
    mulq %rax
    addq %rax, %r9
    adcq %rdx, %r10
    movq %r10, %r11
    movq $0, %r10
    adcq $0, %r10
    movq %r9, 16(%rdi)
    xorq %r9, %r9
    /* Output column 3: accumulate each off-diagonal product once. */
    movq 0(%rsi), %rax
    mulq 24(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 8(%rsi), %rax
    mulq 16(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    addq %rcx, %rcx
    adcq $0, %r10
    addq %r11, %rcx
    adcq $0, %r10
    movq %r10, %r11
    xorl %r10d, %r10d
    movq %rcx, 24(%rdi)
    xorq %rcx, %rcx
    /* Output column 4: accumulate each off-diagonal product once. */
    movq 0(%rsi), %rax
    mulq 32(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 8(%rsi), %rax
    mulq 24(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    addq %r8, %r8
    adcq $0, %r10
    addq %r11, %r8
    adcq $0, %r10
    movq 16(%rsi), %rax
    mulq %rax
    addq %rax, %r8
    adcq %rdx, %r10
    movq %r10, %r11
    movq $0, %r10
    adcq $0, %r10
    movq %r8, 32(%rdi)
    xorq %r8, %r8
    /* Output column 5: accumulate each off-diagonal product once. */
    movq 0(%rsi), %rax
    mulq 40(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 8(%rsi), %rax
    mulq 32(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 16(%rsi), %rax
    mulq 24(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    addq %r9, %r9
    adcq $0, %r10
    addq %r11, %r9
    adcq $0, %r10
    movq %r10, %r11
    xorl %r10d, %r10d
    movq %r9, 40(%rdi)
    xorq %r9, %r9
    /* Output column 6: accumulate each off-diagonal product once. */
    movq 0(%rsi), %rax
    mulq 48(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 8(%rsi), %rax
    mulq 40(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 16(%rsi), %rax
    mulq 32(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    addq %rcx, %rcx
    adcq $0, %r10
    addq %r11, %rcx
    adcq $0, %r10
    movq 24(%rsi), %rax
    mulq %rax
    addq %rax, %rcx
    adcq %rdx, %r10
    movq %r10, %r11
    movq $0, %r10
    adcq $0, %r10
    movq %rcx, 48(%rdi)
    xorq %rcx, %rcx
    /* Output column 7: accumulate each off-diagonal product once. */
    movq 0(%rsi), %rax
    mulq 56(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 8(%rsi), %rax
    mulq 48(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 16(%rsi), %rax
    mulq 40(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 24(%rsi), %rax
    mulq 32(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    addq %r8, %r8
    adcq $0, %r10
    addq %r11, %r8
    adcq $0, %r10
    movq %r10, %r11
    xorl %r10d, %r10d
    movq %r8, 56(%rdi)
    xorq %r8, %r8
    /* Output column 8: accumulate each off-diagonal product once. */
    movq 0(%rsi), %rax
    mulq 64(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 8(%rsi), %rax
    mulq 56(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 16(%rsi), %rax
    mulq 48(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 24(%rsi), %rax
    mulq 40(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    addq %r9, %r9
    adcq $0, %r10
    addq %r11, %r9
    adcq $0, %r10
    movq 32(%rsi), %rax
    mulq %rax
    addq %rax, %r9
    adcq %rdx, %r10
    movq %r10, %r11
    movq $0, %r10
    adcq $0, %r10
    movq %r9, 64(%rdi)
    xorq %r9, %r9
    /* Output column 9: accumulate each off-diagonal product once. */
    movq 0(%rsi), %rax
    mulq 72(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 8(%rsi), %rax
    mulq 64(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 16(%rsi), %rax
    mulq 56(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 24(%rsi), %rax
    mulq 48(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 32(%rsi), %rax
    mulq 40(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    addq %rcx, %rcx
    adcq $0, %r10
    addq %r11, %rcx
    adcq $0, %r10
    movq %r10, %r11
    xorl %r10d, %r10d
    movq %rcx, 72(%rdi)
    xorq %rcx, %rcx
    /* Output column 10: accumulate each off-diagonal product once. */
    movq 0(%rsi), %rax
    mulq 80(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 8(%rsi), %rax
    mulq 72(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 16(%rsi), %rax
    mulq 64(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 24(%rsi), %rax
    mulq 56(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 32(%rsi), %rax
    mulq 48(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    addq %r8, %r8
    adcq $0, %r10
    addq %r11, %r8
    adcq $0, %r10
    movq 40(%rsi), %rax
    mulq %rax
    addq %rax, %r8
    adcq %rdx, %r10
    movq %r10, %r11
    movq $0, %r10
    adcq $0, %r10
    movq %r8, 80(%rdi)
    xorq %r8, %r8
    /* Output column 11: accumulate each off-diagonal product once. */
    movq 0(%rsi), %rax
    mulq 88(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 8(%rsi), %rax
    mulq 80(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 16(%rsi), %rax
    mulq 72(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 24(%rsi), %rax
    mulq 64(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 32(%rsi), %rax
    mulq 56(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 40(%rsi), %rax
    mulq 48(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    addq %r9, %r9
    adcq $0, %r10
    addq %r11, %r9
    adcq $0, %r10
    movq %r10, %r11
    xorl %r10d, %r10d
    movq %r9, 88(%rdi)
    xorq %r9, %r9
    /* Output column 12: accumulate each off-diagonal product once. */
    movq 0(%rsi), %rax
    mulq 96(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 8(%rsi), %rax
    mulq 88(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 16(%rsi), %rax
    mulq 80(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 24(%rsi), %rax
    mulq 72(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 32(%rsi), %rax
    mulq 64(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 40(%rsi), %rax
    mulq 56(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    addq %rcx, %rcx
    adcq $0, %r10
    addq %r11, %rcx
    adcq $0, %r10
    movq 48(%rsi), %rax
    mulq %rax
    addq %rax, %rcx
    adcq %rdx, %r10
    movq %r10, %r11
    movq $0, %r10
    adcq $0, %r10
    movq %rcx, 96(%rdi)
    xorq %rcx, %rcx
    /* Output column 13: accumulate each off-diagonal product once. */
    movq 0(%rsi), %rax
    mulq 104(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 8(%rsi), %rax
    mulq 96(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 16(%rsi), %rax
    mulq 88(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 24(%rsi), %rax
    mulq 80(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 32(%rsi), %rax
    mulq 72(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 40(%rsi), %rax
    mulq 64(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 48(%rsi), %rax
    mulq 56(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    addq %r8, %r8
    adcq $0, %r10
    addq %r11, %r8
    adcq $0, %r10
    movq %r10, %r11
    xorl %r10d, %r10d
    movq %r8, 104(%rdi)
    xorq %r8, %r8
    /* Output column 14: accumulate each off-diagonal product once. */
    movq 0(%rsi), %rax
    mulq 112(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 8(%rsi), %rax
    mulq 104(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 16(%rsi), %rax
    mulq 96(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 24(%rsi), %rax
    mulq 88(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 32(%rsi), %rax
    mulq 80(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 40(%rsi), %rax
    mulq 72(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 48(%rsi), %rax
    mulq 64(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    addq %r9, %r9
    adcq $0, %r10
    addq %r11, %r9
    adcq $0, %r10
    movq 56(%rsi), %rax
    mulq %rax
    addq %rax, %r9
    adcq %rdx, %r10
    movq %r10, %r11
    movq $0, %r10
    adcq $0, %r10
    movq %r9, 112(%rdi)
    xorq %r9, %r9
    /* Output column 15: accumulate each off-diagonal product once. */
    movq 0(%rsi), %rax
    mulq 120(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 8(%rsi), %rax
    mulq 112(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 16(%rsi), %rax
    mulq 104(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 24(%rsi), %rax
    mulq 96(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 32(%rsi), %rax
    mulq 88(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 40(%rsi), %rax
    mulq 80(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 48(%rsi), %rax
    mulq 72(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 56(%rsi), %rax
    mulq 64(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    addq %rcx, %rcx
    adcq $0, %r10
    addq %r11, %rcx
    adcq $0, %r10
    movq %r10, %r11
    xorl %r10d, %r10d
    movq %rcx, 120(%rdi)
    xorq %rcx, %rcx
    /* Output column 16: accumulate each off-diagonal product once. */
    movq 0(%rsi), %rax
    mulq 128(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 8(%rsi), %rax
    mulq 120(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 16(%rsi), %rax
    mulq 112(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 24(%rsi), %rax
    mulq 104(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 32(%rsi), %rax
    mulq 96(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 40(%rsi), %rax
    mulq 88(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 48(%rsi), %rax
    mulq 80(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 56(%rsi), %rax
    mulq 72(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    addq %r8, %r8
    adcq $0, %r10
    addq %r11, %r8
    adcq $0, %r10
    movq 64(%rsi), %rax
    mulq %rax
    addq %rax, %r8
    adcq %rdx, %r10
    movq %r10, %r11
    movq $0, %r10
    adcq $0, %r10
    movq %r8, 128(%rdi)
    xorq %r8, %r8
    /* Output column 17: accumulate each off-diagonal product once. */
    movq 0(%rsi), %rax
    mulq 136(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 8(%rsi), %rax
    mulq 128(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 16(%rsi), %rax
    mulq 120(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 24(%rsi), %rax
    mulq 112(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 32(%rsi), %rax
    mulq 104(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 40(%rsi), %rax
    mulq 96(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 48(%rsi), %rax
    mulq 88(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 56(%rsi), %rax
    mulq 80(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 64(%rsi), %rax
    mulq 72(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    addq %r9, %r9
    adcq $0, %r10
    addq %r11, %r9
    adcq $0, %r10
    movq %r10, %r11
    xorl %r10d, %r10d
    movq %r9, 136(%rdi)
    xorq %r9, %r9
    /* Output column 18: accumulate each off-diagonal product once. */
    movq 8(%rsi), %rax
    mulq 136(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 16(%rsi), %rax
    mulq 128(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 24(%rsi), %rax
    mulq 120(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 32(%rsi), %rax
    mulq 112(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 40(%rsi), %rax
    mulq 104(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 48(%rsi), %rax
    mulq 96(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 56(%rsi), %rax
    mulq 88(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 64(%rsi), %rax
    mulq 80(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    addq %rcx, %rcx
    adcq $0, %r10
    addq %r11, %rcx
    adcq $0, %r10
    movq 72(%rsi), %rax
    mulq %rax
    addq %rax, %rcx
    adcq %rdx, %r10
    movq %r10, %r11
    movq $0, %r10
    adcq $0, %r10
    movq %rcx, 144(%rdi)
    xorq %rcx, %rcx
    /* Output column 19: accumulate each off-diagonal product once. */
    movq 16(%rsi), %rax
    mulq 136(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 24(%rsi), %rax
    mulq 128(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 32(%rsi), %rax
    mulq 120(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 40(%rsi), %rax
    mulq 112(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 48(%rsi), %rax
    mulq 104(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 56(%rsi), %rax
    mulq 96(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 64(%rsi), %rax
    mulq 88(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 72(%rsi), %rax
    mulq 80(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    addq %r8, %r8
    adcq $0, %r10
    addq %r11, %r8
    adcq $0, %r10
    movq %r10, %r11
    xorl %r10d, %r10d
    movq %r8, 152(%rdi)
    xorq %r8, %r8
    /* Output column 20: accumulate each off-diagonal product once. */
    movq 24(%rsi), %rax
    mulq 136(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 32(%rsi), %rax
    mulq 128(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 40(%rsi), %rax
    mulq 120(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 48(%rsi), %rax
    mulq 112(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 56(%rsi), %rax
    mulq 104(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 64(%rsi), %rax
    mulq 96(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 72(%rsi), %rax
    mulq 88(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    addq %r9, %r9
    adcq $0, %r10
    addq %r11, %r9
    adcq $0, %r10
    movq 80(%rsi), %rax
    mulq %rax
    addq %rax, %r9
    adcq %rdx, %r10
    movq %r10, %r11
    movq $0, %r10
    adcq $0, %r10
    movq %r9, 160(%rdi)
    xorq %r9, %r9
    /* Output column 21: accumulate each off-diagonal product once. */
    movq 32(%rsi), %rax
    mulq 136(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 40(%rsi), %rax
    mulq 128(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 48(%rsi), %rax
    mulq 120(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 56(%rsi), %rax
    mulq 112(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 64(%rsi), %rax
    mulq 104(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 72(%rsi), %rax
    mulq 96(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 80(%rsi), %rax
    mulq 88(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    addq %rcx, %rcx
    adcq $0, %r10
    addq %r11, %rcx
    adcq $0, %r10
    movq %r10, %r11
    xorl %r10d, %r10d
    movq %rcx, 168(%rdi)
    xorq %rcx, %rcx
    /* Output column 22: accumulate each off-diagonal product once. */
    movq 40(%rsi), %rax
    mulq 136(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 48(%rsi), %rax
    mulq 128(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 56(%rsi), %rax
    mulq 120(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 64(%rsi), %rax
    mulq 112(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 72(%rsi), %rax
    mulq 104(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 80(%rsi), %rax
    mulq 96(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    addq %r8, %r8
    adcq $0, %r10
    addq %r11, %r8
    adcq $0, %r10
    movq 88(%rsi), %rax
    mulq %rax
    addq %rax, %r8
    adcq %rdx, %r10
    movq %r10, %r11
    movq $0, %r10
    adcq $0, %r10
    movq %r8, 176(%rdi)
    xorq %r8, %r8
    /* Output column 23: accumulate each off-diagonal product once. */
    movq 48(%rsi), %rax
    mulq 136(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 56(%rsi), %rax
    mulq 128(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 64(%rsi), %rax
    mulq 120(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 72(%rsi), %rax
    mulq 112(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 80(%rsi), %rax
    mulq 104(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 88(%rsi), %rax
    mulq 96(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    addq %r9, %r9
    adcq $0, %r10
    addq %r11, %r9
    adcq $0, %r10
    movq %r10, %r11
    xorl %r10d, %r10d
    movq %r9, 184(%rdi)
    xorq %r9, %r9
    /* Output column 24: accumulate each off-diagonal product once. */
    movq 56(%rsi), %rax
    mulq 136(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 64(%rsi), %rax
    mulq 128(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 72(%rsi), %rax
    mulq 120(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 80(%rsi), %rax
    mulq 112(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 88(%rsi), %rax
    mulq 104(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    addq %rcx, %rcx
    adcq $0, %r10
    addq %r11, %rcx
    adcq $0, %r10
    movq 96(%rsi), %rax
    mulq %rax
    addq %rax, %rcx
    adcq %rdx, %r10
    movq %r10, %r11
    movq $0, %r10
    adcq $0, %r10
    movq %rcx, 192(%rdi)
    xorq %rcx, %rcx
    /* Output column 25: accumulate each off-diagonal product once. */
    movq 64(%rsi), %rax
    mulq 136(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 72(%rsi), %rax
    mulq 128(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 80(%rsi), %rax
    mulq 120(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 88(%rsi), %rax
    mulq 112(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 96(%rsi), %rax
    mulq 104(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    addq %r8, %r8
    adcq $0, %r10
    addq %r11, %r8
    adcq $0, %r10
    movq %r10, %r11
    xorl %r10d, %r10d
    movq %r8, 200(%rdi)
    xorq %r8, %r8
    /* Output column 26: accumulate each off-diagonal product once. */
    movq 72(%rsi), %rax
    mulq 136(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 80(%rsi), %rax
    mulq 128(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 88(%rsi), %rax
    mulq 120(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 96(%rsi), %rax
    mulq 112(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    addq %r9, %r9
    adcq $0, %r10
    addq %r11, %r9
    adcq $0, %r10
    movq 104(%rsi), %rax
    mulq %rax
    addq %rax, %r9
    adcq %rdx, %r10
    movq %r10, %r11
    movq $0, %r10
    adcq $0, %r10
    movq %r9, 208(%rdi)
    xorq %r9, %r9
    /* Output column 27: accumulate each off-diagonal product once. */
    movq 80(%rsi), %rax
    mulq 136(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 88(%rsi), %rax
    mulq 128(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 96(%rsi), %rax
    mulq 120(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 104(%rsi), %rax
    mulq 112(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    addq %rcx, %rcx
    adcq $0, %r10
    addq %r11, %rcx
    adcq $0, %r10
    movq %r10, %r11
    xorl %r10d, %r10d
    movq %rcx, 216(%rdi)
    xorq %rcx, %rcx
    /* Output column 28: accumulate each off-diagonal product once. */
    movq 88(%rsi), %rax
    mulq 136(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 96(%rsi), %rax
    mulq 128(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 104(%rsi), %rax
    mulq 120(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    addq %r8, %r8
    adcq $0, %r10
    addq %r11, %r8
    adcq $0, %r10
    movq 112(%rsi), %rax
    mulq %rax
    addq %rax, %r8
    adcq %rdx, %r10
    movq %r10, %r11
    movq $0, %r10
    adcq $0, %r10
    movq %r8, 224(%rdi)
    xorq %r8, %r8
    /* Output column 29: accumulate each off-diagonal product once. */
    movq 96(%rsi), %rax
    mulq 136(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 104(%rsi), %rax
    mulq 128(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 112(%rsi), %rax
    mulq 120(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    addq %r9, %r9
    adcq $0, %r10
    addq %r11, %r9
    adcq $0, %r10
    movq %r10, %r11
    xorl %r10d, %r10d
    movq %r9, 232(%rdi)
    xorq %r9, %r9
    /* Output column 30: accumulate each off-diagonal product once. */
    movq 104(%rsi), %rax
    mulq 136(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 112(%rsi), %rax
    mulq 128(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    addq %rcx, %rcx
    adcq $0, %r10
    addq %r11, %rcx
    adcq $0, %r10
    movq 120(%rsi), %rax
    mulq %rax
    addq %rax, %rcx
    adcq %rdx, %r10
    movq %r10, %r11
    movq $0, %r10
    adcq $0, %r10
    movq %rcx, 240(%rdi)
    xorq %rcx, %rcx
    /* Output column 31: accumulate each off-diagonal product once. */
    movq 112(%rsi), %rax
    mulq 136(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 120(%rsi), %rax
    mulq 128(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    addq %r8, %r8
    adcq $0, %r10
    addq %r11, %r8
    adcq $0, %r10
    movq %r10, %r11
    xorl %r10d, %r10d
    movq %r8, 248(%rdi)
    xorq %r8, %r8
    /* Output column 32: accumulate each off-diagonal product once. */
    movq 120(%rsi), %rax
    mulq 136(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    addq %r9, %r9
    adcq $0, %r10
    addq %r11, %r9
    adcq $0, %r10
    movq 128(%rsi), %rax
    mulq %rax
    addq %rax, %r9
    adcq %rdx, %r10
    movq %r10, %r11
    movq $0, %r10
    adcq $0, %r10
    movq %r9, 256(%rdi)
    xorq %r9, %r9
    /* Output column 33: accumulate each off-diagonal product once. */
    movq 128(%rsi), %rax
    mulq 136(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    addq %rcx, %rcx
    adcq $0, %r10
    addq %r11, %rcx
    adcq $0, %r10
    movq %r10, %r11
    xorl %r10d, %r10d
    movq %rcx, 264(%rdi)
    xorq %rcx, %rcx
    /* Output column 34: accumulate each off-diagonal product once. */
    addq %r8, %r8
    adcq $0, %r10
    addq %r11, %r8
    adcq $0, %r10
    movq 136(%rsi), %rax
    mulq %rax
    addq %rax, %r8
    adcq %rdx, %r10
    movq %r10, %r11
    movq $0, %r10
    adcq $0, %r10
    movq %r8, 272(%rdi)
    movq %r11, 280(%rdi)
    movq %r11, %rax
    ret
    .cfi_endproc
.size .Lsquare_fixed_18, .-.Lsquare_fixed_18

/* Nineteen-word disjoint square avoids recursive setup at the base-case boundary. */
.p2align 6
.type .Lsquare_fixed_19, @function
.Lsquare_fixed_19:
    .cfi_startproc
    endbr64
    xorl %ecx, %ecx
    xorl %r8d, %r8d
    xorl %r9d, %r9d
    xorl %r10d, %r10d
    movq (%rsi), %rax
    mulq %rax
    movq %rax, (%rdi)
    movq %rdx, %r11
    /* Output column 1: accumulate each off-diagonal product once. */
    movq 0(%rsi), %rax
    mulq 8(%rsi)
    movq %rax, %r8
    movq %rdx, %r9
    addq %r8, %r8
    adcq $0, %r10
    addq %r11, %r8
    adcq $0, %r10
    movq %r10, %r11
    xorl %r10d, %r10d
    movq %r8, 8(%rdi)
    xorq %r8, %r8
    /* Output column 2: accumulate each off-diagonal product once. */
    movq 0(%rsi), %rax
    mulq 16(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    addq %r9, %r9
    adcq $0, %r10
    addq %r11, %r9
    adcq $0, %r10
    movq 8(%rsi), %rax
    mulq %rax
    addq %rax, %r9
    adcq %rdx, %r10
    movq %r10, %r11
    movq $0, %r10
    adcq $0, %r10
    movq %r9, 16(%rdi)
    xorq %r9, %r9
    /* Output column 3: accumulate each off-diagonal product once. */
    movq 0(%rsi), %rax
    mulq 24(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 8(%rsi), %rax
    mulq 16(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    addq %rcx, %rcx
    adcq $0, %r10
    addq %r11, %rcx
    adcq $0, %r10
    movq %r10, %r11
    xorl %r10d, %r10d
    movq %rcx, 24(%rdi)
    xorq %rcx, %rcx
    /* Output column 4: accumulate each off-diagonal product once. */
    movq 0(%rsi), %rax
    mulq 32(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 8(%rsi), %rax
    mulq 24(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    addq %r8, %r8
    adcq $0, %r10
    addq %r11, %r8
    adcq $0, %r10
    movq 16(%rsi), %rax
    mulq %rax
    addq %rax, %r8
    adcq %rdx, %r10
    movq %r10, %r11
    movq $0, %r10
    adcq $0, %r10
    movq %r8, 32(%rdi)
    xorq %r8, %r8
    /* Output column 5: accumulate each off-diagonal product once. */
    movq 0(%rsi), %rax
    mulq 40(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 8(%rsi), %rax
    mulq 32(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 16(%rsi), %rax
    mulq 24(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    addq %r9, %r9
    adcq $0, %r10
    addq %r11, %r9
    adcq $0, %r10
    movq %r10, %r11
    xorl %r10d, %r10d
    movq %r9, 40(%rdi)
    xorq %r9, %r9
    /* Output column 6: accumulate each off-diagonal product once. */
    movq 0(%rsi), %rax
    mulq 48(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 8(%rsi), %rax
    mulq 40(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 16(%rsi), %rax
    mulq 32(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    addq %rcx, %rcx
    adcq $0, %r10
    addq %r11, %rcx
    adcq $0, %r10
    movq 24(%rsi), %rax
    mulq %rax
    addq %rax, %rcx
    adcq %rdx, %r10
    movq %r10, %r11
    movq $0, %r10
    adcq $0, %r10
    movq %rcx, 48(%rdi)
    xorq %rcx, %rcx
    /* Output column 7: accumulate each off-diagonal product once. */
    movq 0(%rsi), %rax
    mulq 56(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 8(%rsi), %rax
    mulq 48(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 16(%rsi), %rax
    mulq 40(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 24(%rsi), %rax
    mulq 32(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    addq %r8, %r8
    adcq $0, %r10
    addq %r11, %r8
    adcq $0, %r10
    movq %r10, %r11
    xorl %r10d, %r10d
    movq %r8, 56(%rdi)
    xorq %r8, %r8
    /* Output column 8: accumulate each off-diagonal product once. */
    movq 0(%rsi), %rax
    mulq 64(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 8(%rsi), %rax
    mulq 56(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 16(%rsi), %rax
    mulq 48(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 24(%rsi), %rax
    mulq 40(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    addq %r9, %r9
    adcq $0, %r10
    addq %r11, %r9
    adcq $0, %r10
    movq 32(%rsi), %rax
    mulq %rax
    addq %rax, %r9
    adcq %rdx, %r10
    movq %r10, %r11
    movq $0, %r10
    adcq $0, %r10
    movq %r9, 64(%rdi)
    xorq %r9, %r9
    /* Output column 9: accumulate each off-diagonal product once. */
    movq 0(%rsi), %rax
    mulq 72(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 8(%rsi), %rax
    mulq 64(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 16(%rsi), %rax
    mulq 56(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 24(%rsi), %rax
    mulq 48(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 32(%rsi), %rax
    mulq 40(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    addq %rcx, %rcx
    adcq $0, %r10
    addq %r11, %rcx
    adcq $0, %r10
    movq %r10, %r11
    xorl %r10d, %r10d
    movq %rcx, 72(%rdi)
    xorq %rcx, %rcx
    /* Output column 10: accumulate each off-diagonal product once. */
    movq 0(%rsi), %rax
    mulq 80(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 8(%rsi), %rax
    mulq 72(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 16(%rsi), %rax
    mulq 64(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 24(%rsi), %rax
    mulq 56(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 32(%rsi), %rax
    mulq 48(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    addq %r8, %r8
    adcq $0, %r10
    addq %r11, %r8
    adcq $0, %r10
    movq 40(%rsi), %rax
    mulq %rax
    addq %rax, %r8
    adcq %rdx, %r10
    movq %r10, %r11
    movq $0, %r10
    adcq $0, %r10
    movq %r8, 80(%rdi)
    xorq %r8, %r8
    /* Output column 11: accumulate each off-diagonal product once. */
    movq 0(%rsi), %rax
    mulq 88(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 8(%rsi), %rax
    mulq 80(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 16(%rsi), %rax
    mulq 72(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 24(%rsi), %rax
    mulq 64(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 32(%rsi), %rax
    mulq 56(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 40(%rsi), %rax
    mulq 48(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    addq %r9, %r9
    adcq $0, %r10
    addq %r11, %r9
    adcq $0, %r10
    movq %r10, %r11
    xorl %r10d, %r10d
    movq %r9, 88(%rdi)
    xorq %r9, %r9
    /* Output column 12: accumulate each off-diagonal product once. */
    movq 0(%rsi), %rax
    mulq 96(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 8(%rsi), %rax
    mulq 88(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 16(%rsi), %rax
    mulq 80(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 24(%rsi), %rax
    mulq 72(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 32(%rsi), %rax
    mulq 64(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 40(%rsi), %rax
    mulq 56(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    addq %rcx, %rcx
    adcq $0, %r10
    addq %r11, %rcx
    adcq $0, %r10
    movq 48(%rsi), %rax
    mulq %rax
    addq %rax, %rcx
    adcq %rdx, %r10
    movq %r10, %r11
    movq $0, %r10
    adcq $0, %r10
    movq %rcx, 96(%rdi)
    xorq %rcx, %rcx
    /* Output column 13: accumulate each off-diagonal product once. */
    movq 0(%rsi), %rax
    mulq 104(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 8(%rsi), %rax
    mulq 96(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 16(%rsi), %rax
    mulq 88(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 24(%rsi), %rax
    mulq 80(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 32(%rsi), %rax
    mulq 72(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 40(%rsi), %rax
    mulq 64(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 48(%rsi), %rax
    mulq 56(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    addq %r8, %r8
    adcq $0, %r10
    addq %r11, %r8
    adcq $0, %r10
    movq %r10, %r11
    xorl %r10d, %r10d
    movq %r8, 104(%rdi)
    xorq %r8, %r8
    /* Output column 14: accumulate each off-diagonal product once. */
    movq 0(%rsi), %rax
    mulq 112(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 8(%rsi), %rax
    mulq 104(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 16(%rsi), %rax
    mulq 96(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 24(%rsi), %rax
    mulq 88(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 32(%rsi), %rax
    mulq 80(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 40(%rsi), %rax
    mulq 72(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 48(%rsi), %rax
    mulq 64(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    addq %r9, %r9
    adcq $0, %r10
    addq %r11, %r9
    adcq $0, %r10
    movq 56(%rsi), %rax
    mulq %rax
    addq %rax, %r9
    adcq %rdx, %r10
    movq %r10, %r11
    movq $0, %r10
    adcq $0, %r10
    movq %r9, 112(%rdi)
    xorq %r9, %r9
    /* Output column 15: accumulate each off-diagonal product once. */
    movq 0(%rsi), %rax
    mulq 120(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 8(%rsi), %rax
    mulq 112(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 16(%rsi), %rax
    mulq 104(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 24(%rsi), %rax
    mulq 96(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 32(%rsi), %rax
    mulq 88(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 40(%rsi), %rax
    mulq 80(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 48(%rsi), %rax
    mulq 72(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 56(%rsi), %rax
    mulq 64(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    addq %rcx, %rcx
    adcq $0, %r10
    addq %r11, %rcx
    adcq $0, %r10
    movq %r10, %r11
    xorl %r10d, %r10d
    movq %rcx, 120(%rdi)
    xorq %rcx, %rcx
    /* Output column 16: accumulate each off-diagonal product once. */
    movq 0(%rsi), %rax
    mulq 128(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 8(%rsi), %rax
    mulq 120(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 16(%rsi), %rax
    mulq 112(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 24(%rsi), %rax
    mulq 104(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 32(%rsi), %rax
    mulq 96(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 40(%rsi), %rax
    mulq 88(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 48(%rsi), %rax
    mulq 80(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 56(%rsi), %rax
    mulq 72(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    addq %r8, %r8
    adcq $0, %r10
    addq %r11, %r8
    adcq $0, %r10
    movq 64(%rsi), %rax
    mulq %rax
    addq %rax, %r8
    adcq %rdx, %r10
    movq %r10, %r11
    movq $0, %r10
    adcq $0, %r10
    movq %r8, 128(%rdi)
    xorq %r8, %r8
    /* Output column 17: accumulate each off-diagonal product once. */
    movq 0(%rsi), %rax
    mulq 136(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 8(%rsi), %rax
    mulq 128(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 16(%rsi), %rax
    mulq 120(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 24(%rsi), %rax
    mulq 112(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 32(%rsi), %rax
    mulq 104(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 40(%rsi), %rax
    mulq 96(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 48(%rsi), %rax
    mulq 88(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 56(%rsi), %rax
    mulq 80(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 64(%rsi), %rax
    mulq 72(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    addq %r9, %r9
    adcq $0, %r10
    addq %r11, %r9
    adcq $0, %r10
    movq %r10, %r11
    xorl %r10d, %r10d
    movq %r9, 136(%rdi)
    xorq %r9, %r9
    /* Output column 18: accumulate each off-diagonal product once. */
    movq 0(%rsi), %rax
    mulq 144(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 8(%rsi), %rax
    mulq 136(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 16(%rsi), %rax
    mulq 128(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 24(%rsi), %rax
    mulq 120(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 32(%rsi), %rax
    mulq 112(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 40(%rsi), %rax
    mulq 104(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 48(%rsi), %rax
    mulq 96(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 56(%rsi), %rax
    mulq 88(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 64(%rsi), %rax
    mulq 80(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    addq %rcx, %rcx
    adcq $0, %r10
    addq %r11, %rcx
    adcq $0, %r10
    movq 72(%rsi), %rax
    mulq %rax
    addq %rax, %rcx
    adcq %rdx, %r10
    movq %r10, %r11
    movq $0, %r10
    adcq $0, %r10
    movq %rcx, 144(%rdi)
    xorq %rcx, %rcx
    /* Output column 19: accumulate each off-diagonal product once. */
    movq 8(%rsi), %rax
    mulq 144(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 16(%rsi), %rax
    mulq 136(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 24(%rsi), %rax
    mulq 128(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 32(%rsi), %rax
    mulq 120(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 40(%rsi), %rax
    mulq 112(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 48(%rsi), %rax
    mulq 104(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 56(%rsi), %rax
    mulq 96(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 64(%rsi), %rax
    mulq 88(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 72(%rsi), %rax
    mulq 80(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    addq %r8, %r8
    adcq $0, %r10
    addq %r11, %r8
    adcq $0, %r10
    movq %r10, %r11
    xorl %r10d, %r10d
    movq %r8, 152(%rdi)
    xorq %r8, %r8
    /* Output column 20: accumulate each off-diagonal product once. */
    movq 16(%rsi), %rax
    mulq 144(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 24(%rsi), %rax
    mulq 136(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 32(%rsi), %rax
    mulq 128(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 40(%rsi), %rax
    mulq 120(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 48(%rsi), %rax
    mulq 112(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 56(%rsi), %rax
    mulq 104(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 64(%rsi), %rax
    mulq 96(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 72(%rsi), %rax
    mulq 88(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    addq %r9, %r9
    adcq $0, %r10
    addq %r11, %r9
    adcq $0, %r10
    movq 80(%rsi), %rax
    mulq %rax
    addq %rax, %r9
    adcq %rdx, %r10
    movq %r10, %r11
    movq $0, %r10
    adcq $0, %r10
    movq %r9, 160(%rdi)
    xorq %r9, %r9
    /* Output column 21: accumulate each off-diagonal product once. */
    movq 24(%rsi), %rax
    mulq 144(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 32(%rsi), %rax
    mulq 136(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 40(%rsi), %rax
    mulq 128(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 48(%rsi), %rax
    mulq 120(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 56(%rsi), %rax
    mulq 112(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 64(%rsi), %rax
    mulq 104(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 72(%rsi), %rax
    mulq 96(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 80(%rsi), %rax
    mulq 88(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    addq %rcx, %rcx
    adcq $0, %r10
    addq %r11, %rcx
    adcq $0, %r10
    movq %r10, %r11
    xorl %r10d, %r10d
    movq %rcx, 168(%rdi)
    xorq %rcx, %rcx
    /* Output column 22: accumulate each off-diagonal product once. */
    movq 32(%rsi), %rax
    mulq 144(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 40(%rsi), %rax
    mulq 136(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 48(%rsi), %rax
    mulq 128(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 56(%rsi), %rax
    mulq 120(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 64(%rsi), %rax
    mulq 112(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 72(%rsi), %rax
    mulq 104(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 80(%rsi), %rax
    mulq 96(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    addq %r8, %r8
    adcq $0, %r10
    addq %r11, %r8
    adcq $0, %r10
    movq 88(%rsi), %rax
    mulq %rax
    addq %rax, %r8
    adcq %rdx, %r10
    movq %r10, %r11
    movq $0, %r10
    adcq $0, %r10
    movq %r8, 176(%rdi)
    xorq %r8, %r8
    /* Output column 23: accumulate each off-diagonal product once. */
    movq 40(%rsi), %rax
    mulq 144(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 48(%rsi), %rax
    mulq 136(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 56(%rsi), %rax
    mulq 128(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 64(%rsi), %rax
    mulq 120(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 72(%rsi), %rax
    mulq 112(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 80(%rsi), %rax
    mulq 104(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 88(%rsi), %rax
    mulq 96(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    addq %r9, %r9
    adcq $0, %r10
    addq %r11, %r9
    adcq $0, %r10
    movq %r10, %r11
    xorl %r10d, %r10d
    movq %r9, 184(%rdi)
    xorq %r9, %r9
    /* Output column 24: accumulate each off-diagonal product once. */
    movq 48(%rsi), %rax
    mulq 144(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 56(%rsi), %rax
    mulq 136(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 64(%rsi), %rax
    mulq 128(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 72(%rsi), %rax
    mulq 120(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 80(%rsi), %rax
    mulq 112(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 88(%rsi), %rax
    mulq 104(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    addq %rcx, %rcx
    adcq $0, %r10
    addq %r11, %rcx
    adcq $0, %r10
    movq 96(%rsi), %rax
    mulq %rax
    addq %rax, %rcx
    adcq %rdx, %r10
    movq %r10, %r11
    movq $0, %r10
    adcq $0, %r10
    movq %rcx, 192(%rdi)
    xorq %rcx, %rcx
    /* Output column 25: accumulate each off-diagonal product once. */
    movq 56(%rsi), %rax
    mulq 144(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 64(%rsi), %rax
    mulq 136(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 72(%rsi), %rax
    mulq 128(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 80(%rsi), %rax
    mulq 120(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 88(%rsi), %rax
    mulq 112(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 96(%rsi), %rax
    mulq 104(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    addq %r8, %r8
    adcq $0, %r10
    addq %r11, %r8
    adcq $0, %r10
    movq %r10, %r11
    xorl %r10d, %r10d
    movq %r8, 200(%rdi)
    xorq %r8, %r8
    /* Output column 26: accumulate each off-diagonal product once. */
    movq 64(%rsi), %rax
    mulq 144(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 72(%rsi), %rax
    mulq 136(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 80(%rsi), %rax
    mulq 128(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 88(%rsi), %rax
    mulq 120(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 96(%rsi), %rax
    mulq 112(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    addq %r9, %r9
    adcq $0, %r10
    addq %r11, %r9
    adcq $0, %r10
    movq 104(%rsi), %rax
    mulq %rax
    addq %rax, %r9
    adcq %rdx, %r10
    movq %r10, %r11
    movq $0, %r10
    adcq $0, %r10
    movq %r9, 208(%rdi)
    xorq %r9, %r9
    /* Output column 27: accumulate each off-diagonal product once. */
    movq 72(%rsi), %rax
    mulq 144(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 80(%rsi), %rax
    mulq 136(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 88(%rsi), %rax
    mulq 128(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 96(%rsi), %rax
    mulq 120(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 104(%rsi), %rax
    mulq 112(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    addq %rcx, %rcx
    adcq $0, %r10
    addq %r11, %rcx
    adcq $0, %r10
    movq %r10, %r11
    xorl %r10d, %r10d
    movq %rcx, 216(%rdi)
    xorq %rcx, %rcx
    /* Output column 28: accumulate each off-diagonal product once. */
    movq 80(%rsi), %rax
    mulq 144(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 88(%rsi), %rax
    mulq 136(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 96(%rsi), %rax
    mulq 128(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 104(%rsi), %rax
    mulq 120(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    addq %r8, %r8
    adcq $0, %r10
    addq %r11, %r8
    adcq $0, %r10
    movq 112(%rsi), %rax
    mulq %rax
    addq %rax, %r8
    adcq %rdx, %r10
    movq %r10, %r11
    movq $0, %r10
    adcq $0, %r10
    movq %r8, 224(%rdi)
    xorq %r8, %r8
    /* Output column 29: accumulate each off-diagonal product once. */
    movq 88(%rsi), %rax
    mulq 144(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 96(%rsi), %rax
    mulq 136(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 104(%rsi), %rax
    mulq 128(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 112(%rsi), %rax
    mulq 120(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    addq %r9, %r9
    adcq $0, %r10
    addq %r11, %r9
    adcq $0, %r10
    movq %r10, %r11
    xorl %r10d, %r10d
    movq %r9, 232(%rdi)
    xorq %r9, %r9
    /* Output column 30: accumulate each off-diagonal product once. */
    movq 96(%rsi), %rax
    mulq 144(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 104(%rsi), %rax
    mulq 136(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 112(%rsi), %rax
    mulq 128(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    addq %rcx, %rcx
    adcq $0, %r10
    addq %r11, %rcx
    adcq $0, %r10
    movq 120(%rsi), %rax
    mulq %rax
    addq %rax, %rcx
    adcq %rdx, %r10
    movq %r10, %r11
    movq $0, %r10
    adcq $0, %r10
    movq %rcx, 240(%rdi)
    xorq %rcx, %rcx
    /* Output column 31: accumulate each off-diagonal product once. */
    movq 104(%rsi), %rax
    mulq 144(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 112(%rsi), %rax
    mulq 136(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    movq 120(%rsi), %rax
    mulq 128(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    addq %r8, %r8
    adcq $0, %r10
    addq %r11, %r8
    adcq $0, %r10
    movq %r10, %r11
    xorl %r10d, %r10d
    movq %r8, 248(%rdi)
    xorq %r8, %r8
    /* Output column 32: accumulate each off-diagonal product once. */
    movq 112(%rsi), %rax
    mulq 144(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    movq 120(%rsi), %rax
    mulq 136(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    addq %r9, %r9
    adcq $0, %r10
    addq %r11, %r9
    adcq $0, %r10
    movq 128(%rsi), %rax
    mulq %rax
    addq %rax, %r9
    adcq %rdx, %r10
    movq %r10, %r11
    movq $0, %r10
    adcq $0, %r10
    movq %r9, 256(%rdi)
    xorq %r9, %r9
    /* Output column 33: accumulate each off-diagonal product once. */
    movq 120(%rsi), %rax
    mulq 144(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    movq 128(%rsi), %rax
    mulq 136(%rsi)
    addq %rax, %rcx
    adcq %rdx, %r8
    adcq $0, %r9
    addq %rcx, %rcx
    adcq $0, %r10
    addq %r11, %rcx
    adcq $0, %r10
    movq %r10, %r11
    xorl %r10d, %r10d
    movq %rcx, 264(%rdi)
    xorq %rcx, %rcx
    /* Output column 34: accumulate each off-diagonal product once. */
    movq 128(%rsi), %rax
    mulq 144(%rsi)
    addq %rax, %r8
    adcq %rdx, %r9
    adcq $0, %rcx
    addq %r8, %r8
    adcq $0, %r10
    addq %r11, %r8
    adcq $0, %r10
    movq 136(%rsi), %rax
    mulq %rax
    addq %rax, %r8
    adcq %rdx, %r10
    movq %r10, %r11
    movq $0, %r10
    adcq $0, %r10
    movq %r8, 272(%rdi)
    xorq %r8, %r8
    /* Output column 35: accumulate each off-diagonal product once. */
    movq 136(%rsi), %rax
    mulq 144(%rsi)
    addq %rax, %r9
    adcq %rdx, %rcx
    adcq $0, %r8
    addq %r9, %r9
    adcq $0, %r10
    addq %r11, %r9
    adcq $0, %r10
    movq %r10, %r11
    xorl %r10d, %r10d
    movq %r9, 280(%rdi)
    xorq %r9, %r9
    /* Output column 36: accumulate each off-diagonal product once. */
    addq %rcx, %rcx
    adcq $0, %r10
    addq %r11, %rcx
    adcq $0, %r10
    movq 144(%rsi), %rax
    mulq %rax
    addq %rax, %rcx
    adcq %rdx, %r10
    movq %r10, %r11
    movq $0, %r10
    adcq $0, %r10
    movq %rcx, 288(%rdi)
    movq %r11, 296(%rdi)
    movq %r11, %rax
    ret
    .cfi_endproc
.size .Lsquare_fixed_19, .-.Lsquare_fixed_19

/* Exact interpolation division, SysV words RDI and count RSI. The inverse
 * supplies each quotient digit; two thresholds and the low-word subtraction
 * borrow supply the next carry. Carry is always 0, 1 or 2, so SETB CL safely
 * replaces it without an extra zero-extension. No saved registers or frame.
 * Four-word groups reduce loop overhead without changing the serial identity. */
.p2align 4
.globl numz_multiply_divide_three_exact
.type numz_multiply_divide_three_exact, @function
numz_multiply_divide_three_exact:
    .cfi_startproc
    endbr64
    movq %rsi, %rax
    testq %rsi, %rsi
    jz .Ldivide_three_return
    movabsq $0xaaaaaaaaaaaaaaab, %r8
    movabsq $0x5555555555555556, %r9
    movq %r8, %r10
    xorl %ecx, %ecx
    movq %rsi, %rdx
    movq %rsi, %r11
    shrq $2, %rdx
    andq $3, %r11
    testq %rdx, %rdx
    jz .Ldivide_three_tail
.p2align 4
.Ldivide_three_four:
    movq 0(%rdi), %rax
    subq %rcx, %rax
    setb %cl
    imulq %r8, %rax
    cmpq %r9, %rax
    sbbq $-1, %rcx
    cmpq %r10, %rax
    sbbq $-1, %rcx
    movq %rax, 0(%rdi)
    movq 8(%rdi), %rax
    subq %rcx, %rax
    setb %cl
    imulq %r8, %rax
    cmpq %r9, %rax
    sbbq $-1, %rcx
    cmpq %r10, %rax
    sbbq $-1, %rcx
    movq %rax, 8(%rdi)
    movq 16(%rdi), %rax
    subq %rcx, %rax
    setb %cl
    imulq %r8, %rax
    cmpq %r9, %rax
    sbbq $-1, %rcx
    cmpq %r10, %rax
    sbbq $-1, %rcx
    movq %rax, 16(%rdi)
    movq 24(%rdi), %rax
    subq %rcx, %rax
    setb %cl
    imulq %r8, %rax
    cmpq %r9, %rax
    sbbq $-1, %rcx
    cmpq %r10, %rax
    sbbq $-1, %rcx
    movq %rax, 24(%rdi)
    addq $32, %rdi
    decq %rdx
    jnz .Ldivide_three_four
.Ldivide_three_tail:
    testq %r11, %r11
    jz .Ldivide_three_finish
.Ldivide_three_one:
    movq (%rdi), %rax
    subq %rcx, %rax
    setb %cl
    imulq %r8, %rax
    cmpq %r9, %rax
    sbbq $-1, %rcx
    cmpq %r10, %rax
    sbbq $-1, %rcx
    movq %rax, (%rdi)
    addq $8, %rdi
    decq %r11
    jnz .Ldivide_three_one
.Ldivide_three_finish:
    testq %rcx, %rcx
    jnz .Ldivide_three_invalid
    movq %rsi, %rax
.Ldivide_three_trim:
    cmpq $0, -8(%rdi)
    jne .Ldivide_three_return
    subq $8, %rdi
    decq %rax
    jnz .Ldivide_three_trim
.Ldivide_three_return:
    ret
.Ldivide_three_invalid:
    jmp abort@PLT
    .cfi_endproc
.size numz_multiply_divide_three_exact, .-numz_multiply_divide_three_exact

/* SysV output RDI, input RSI, count RDX, divisor RCX. Return the two INTEGER
 * result fields in RAX (normalised length) and RDX (remainder).
 * High-to-low division permits the exact output/input alias. The previous
 * remainder is strictly below the divisor, so DIV cannot overflow. The
 * normalised quotient loses at most one input word. This short path needs no
 * saved registers or frame; the longer reciprocal path saves its own registers. */
.p2align 4
.globl numz_words_div_word
.type numz_words_div_word, @function
numz_words_div_word:
    .cfi_startproc
    endbr64
    movq %rdx, %r9
    movq %rdx, %r10
    xorl %edx, %edx
    testq %r9, %r9
    jz .Ldiv_word_empty
    /* A normalised dividend's top digit can yield one known zero quotient
     * digit. Consume it once and carry its remainder into either algorithm. */
    movq -8(%rsi,%r9,8), %rax
    cmpq %rcx, %rax
    jb .Ldiv_word_skip_top
    /* A divisor in the upper half of a word makes the first quotient digit
     * at most one. The preceding comparison has already excluded zero. */
    testq %rcx, %rcx
    js .Ldiv_word_top_one
.Ldiv_word_choose:
    /* Consuming the prefix removes a cheap one-word quotient step, leaving
     * the same number of potentially two-word DIV steps. Keep that crossover. */
    cmpq $5, %r10
    jae .Ldiv_word_reciprocal
.p2align 4
.Ldiv_word_loop:
    movq -8(%rsi,%r9,8), %rax
    divq %rcx
    movq %rax, -8(%rdi,%r9,8)
    decq %r9
    jnz .Ldiv_word_loop
.Ldiv_word_finish:
    movq %r10, %rax
    cmpq $1, -8(%rdi,%r10,8)
    sbbq $0, %rax
    ret
.Ldiv_word_skip_top:
    movq %rax, %rdx
    movq $0, -8(%rdi,%r9,8)
    decq %r9
    jnz .Ldiv_word_choose
    jmp .Ldiv_word_finish
.Ldiv_word_top_one:
    subq %rcx, %rax
    movq %rax, %rdx
    movq $1, -8(%rdi,%r9,8)
    decq %r9
    jnz .Ldiv_word_choose
    jmp .Ldiv_word_finish
.Ldiv_word_empty:
    xorl %eax, %eax
    ret
/* Stream normalised digits into the reciprocal recurrence. The zero-shift
 * loop reads ordinary digits directly; the shifted loop reads the next lower
 * original word before any exact alias can overwrite the current one. This
 * removes the normalisation copy/pass and its extra saved count register. */
.p2align 4
.Ldiv_word_reciprocal:
    /* Every power-of-two divisor needs only a shift and remainder mask.
     * Keep tiny spans on their already-cheap path; this test is amortised
     * over the longer span before spending a DIV to form its reciprocal. */
    leaq -1(%rcx), %r8
    testq %rcx, %r8
    jz .Ldiv_word_power_two
    cmpq $32, %r10
    jb .Ldiv_word_reciprocal_setup
    testq %rcx, %rcx
    js .Ldiv_word_reciprocal_setup
    /* A divisor within 2^-12 of B after normalisation has a very small
     * reciprocal correction: the original per-digit branch is predictable.
     * Retain that cheaper recurrence for this complete numerical class. */
    movq %rcx, %r11
    bsrq %rcx, %rcx
    xorl $63, %ecx
    movq %r11, %r8
    shlq %cl, %r8
    movq %r11, %rcx
    shrq $52, %r8
    cmpl $4095, %r8d
    je .Ldiv_word_reciprocal_setup
    /* The selected wider-reciprocal backend consumes the remaining span.
     * Preserve the already consumed prefix and original length. */
    movq %r9, %r8
    movq %rdx, %r9
    movq %r10, %rdx
    jmp numz_divide_word_pairs@PLT
.Ldiv_word_reciprocal_setup:
    pushq %r12
    .cfi_adjust_cfa_offset 8
    .cfi_offset %r12, -16
    pushq %r13
    .cfi_adjust_cfa_offset 8
    .cfi_offset %r13, -24
    pushq %r14
    .cfi_adjust_cfa_offset 8
    .cfi_offset %r14, -32
    pushq %r15
    .cfi_adjust_cfa_offset 8
    .cfi_offset %r15, -40
    movq %rdx, %r15
    movq %rcx, %r8
    bsrq %r8, %rcx
    xorq $63, %rcx
    shlq %cl, %r8
    /* The lower-estimate recurrence accepts 1<=c<=2^32. Test c-1,
     * including the endpoint without forming an inexact reciprocal there. */
    movq %r8, %r11
    negq %r11
    leaq -1(%r11), %rax
    shrq $32, %rax
    jz .Ldiv_word_near_ready
    movq %r8, %rdx
    notq %rdx
    movq $-1, %rax
    divq %r8
    movq %rax, %r11
    /* The existing inverse DIV also recognises repeated reciprocal digits:
     * remainder=B-D-1 implies v*D=(B-1)*(B-D), so both inverse digits are v.
     * Its three-product pair reduction amortises preparation sooner. Keep
     * unrelated short divisors on this already-prepared scalar recurrence. */
    cmpq $16, %r10
    jb .Ldiv_word_inverse_ready
    cmpq $32, %r10
    jae .Ldiv_word_try_lower_estimate
    movq %r8, %r12
    notq %r12
    cmpq %r12, %rdx
    je .Ldiv_word_repeated_pairs
.Ldiv_word_inverse_ready:
    movq %r15, %rdx
    testl %ecx, %ecx
    jz .Ldiv_word_normalised_loop
    movq -8(%rsi,%r9,8), %r13
    movq -16(%rsi,%r9,8), %r14
    shldq %cl, %r13, %rdx
    decq %r9
    /* Process indices >=2 in pairs, with two original digits in registers.
     * Advance the lookahead during the preceding digit's multiply chain.
     * Indices one and zero are peeled to avoid any out-of-span preload. */
    testb $1, %r9b
    jz .Ldiv_word_shifted_second
.p2align 4
.Ldiv_word_shifted_loop:
    movq %r13, %r15
    shldq %cl, %r14, %r15
    movq %r14, %r13
    movq -16(%rsi,%r9,8), %r14
    leaq 1(%rdx), %r12
    movq %rdx, %rax
    mulq %r11
    addq %r15, %rax
    adcq %r12, %rdx
    movq %rdx, %r12
    imulq %r8, %r12
    subq %r12, %r15
    cmpq %r15, %rax
    jae .Ldiv_word_pair_check_low
    decq %rdx
    addq %r8, %r15
.Ldiv_word_pair_check_low:
    cmpq %r8, %r15
    jae .Ldiv_word_pair_low
.Ldiv_word_pair_store:
    movq %rdx, (%rdi,%r9,8)
    movq %r15, %rdx
    decq %r9
.Ldiv_word_shifted_second:
    movq %r13, %r15
    shldq %cl, %r14, %r15
    movq %r14, %r13
    movq -16(%rsi,%r9,8), %r14
.Ldiv_word_shifted_estimate:
    leaq 1(%rdx), %r12
    movq %rdx, %rax
    mulq %r11
    addq %r15, %rax
    adcq %r12, %rdx
    movq %rdx, %r12
    imulq %r8, %r12
    subq %r12, %r15
    cmpq %r15, %rax
    jae .Ldiv_word_shifted_check_low
    decq %rdx
    addq %r8, %r15
.Ldiv_word_shifted_check_low:
    cmpq %r8, %r15
    jae .Ldiv_word_shifted_low
.Ldiv_word_shifted_store:
    movq %rdx, (%rdi,%r9,8)
    movq %r15, %rdx
    decq %r9
    cmpq $1, %r9
    ja .Ldiv_word_shifted_loop
.Ldiv_word_shifted_penultimate:
    movq %r13, %r15
    shldq %cl, %r14, %r15
    leaq 1(%rdx), %r12
    movq %rdx, %rax
    mulq %r11
    addq %r15, %rax
    adcq %r12, %rdx
    movq %rdx, %r12
    imulq %r8, %r12
    subq %r12, %r15
    cmpq %r15, %rax
    jae .Ldiv_word_penultimate_check_low
    decq %rdx
    addq %r8, %r15
.Ldiv_word_penultimate_check_low:
    cmpq %r8, %r15
    jae .Ldiv_word_penultimate_low
.Ldiv_word_penultimate_store:
    movq %rdx, 8(%rdi)
    movq %r15, %rdx
.Ldiv_word_shifted_last:
    /* Both tail digits are completely peeled. No iteration checks whether
     * its lookahead has crossed the lower end of the original input. */
    movq %r14, %r15
    shlq %cl, %r15
    leaq 1(%rdx), %r12
    movq %rdx, %rax
    mulq %r11
    addq %r15, %rax
    adcq %r12, %rdx
    movq %rdx, %r12
    imulq %r8, %r12
    subq %r12, %r15
    cmpq %r15, %rax
    jae .Ldiv_word_last_check_low
    decq %rdx
    addq %r8, %r15
.Ldiv_word_last_check_low:
    cmpq %r8, %r15
    jb .Ldiv_word_last_store
    incq %rdx
    subq %r8, %r15
.Ldiv_word_last_store:
    movq %rdx, (%rdi)
    movq %r15, %rdx
    jmp .Ldiv_word_complete
.p2align 4
.Ldiv_word_normalised_loop:
    decq %r9
    movq (%rsi,%r9,8), %r15
    leaq 1(%rdx), %r12
    movq %rdx, %rax
    mulq %r11
    addq %r15, %rax
    adcq %r12, %rdx
    movq %rdx, %r12
    imulq %r8, %r12
    subq %r12, %r15
    cmpq %r15, %rax
    jae .Ldiv_word_normalised_check_low
    decq %rdx
    addq %r8, %r15
.Ldiv_word_normalised_check_low:
    cmpq %r8, %r15
    jae .Ldiv_word_normalised_low
.Ldiv_word_normalised_store:
    movq %rdx, (%rdi,%r9,8)
    movq %r15, %rdx
    testq %r9, %r9
    jnz .Ldiv_word_normalised_loop
.Ldiv_word_complete:
    shrq %cl, %rdx
    movq %r10, %rax
    cmpq $1, -8(%rdi,%r10,8)
    sbbq $0, %rax
    .cfi_remember_state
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
    ret
    .cfi_restore_state
.Ldiv_word_pair_low:
    incq %rdx
    subq %r8, %r15
    jmp .Ldiv_word_pair_store
.Ldiv_word_shifted_low:
    incq %rdx
    subq %r8, %r15
    jmp .Ldiv_word_shifted_store
.Ldiv_word_penultimate_low:
    incq %rdx
    subq %r8, %r15
    jmp .Ldiv_word_penultimate_store
.Ldiv_word_normalised_low:
    incq %rdx
    subq %r8, %r15
    jmp .Ldiv_word_normalised_store
/* Let (B+v)*D=B^2-1-r. For N=nh*B+n0, the lower estimate
 * q=floor(nh+(nh*v+n0)/B) has non-negative pre-floor error
 * E=(nh*(r+1)+n0*(B-D))/(B*D). Its worst case is at
 * nh=D-1,n0=B-1. Test (D-1)*(r+1)<=(D-c)*B+c, c=B-D,
 * which is exactly E<=1. Thus q is exact or one low, and the
 * complete remainder lies in[0,2D). For t=lo(nh*v+n0),
 * t-R=s*c-E*D with s=t/B, hence -D<=t-R<c. Thus
 * w=(R-D) modB is <=t exactly when R>=D. Form w as
 * lo(R)+c with LEA, retaining only the low product q0*D.
 * This removes the high-product borrow chain. No DIV is added. */
.Ldiv_word_try_lower_estimate:
    leaq 1(%rdx), %rax
    leaq -1(%r8), %r12
    mulq %r12
    movq %r8, %r12
    negq %r12
    movq %r8, %r13
    subq %r12, %r13
    cmpq %r13, %rdx
    jb .Ldiv_word_lower_ready
    ja .Ldiv_word_inverse_ready
    cmpq %r12, %rax
    ja .Ldiv_word_inverse_ready
.Ldiv_word_lower_ready:
    .cfi_remember_state
    pushq %rbx
    .cfi_adjust_cfa_offset 8
    .cfi_offset %rbx, -48
    movq %r8, %rbx
    negq %rbx
    movq %r15, %rdx
    testl %ecx, %ecx
    jz .Ldiv_word_lower_normalised_loop
    movq -8(%rsi,%r9,8), %r13
    movq -16(%rsi,%r9,8), %r14
    shldq %cl, %r13, %rdx
    decq %r9
    testb $1, %r9b
    jz .Ldiv_word_lower_second
.p2align 4
.Ldiv_word_lower_loop:
    movq %r13, %r15
    shldq %cl, %r14, %r15
    movq %r14, %r13
    movq -16(%rsi,%r9,8), %r14
    movq %rdx, %r12
    movq %rdx, %rax
    mulq %r11
    addq %r15, %rax
    adcq %r12, %rdx
    movq %rdx, %r12
    imulq %r8, %r12
    subq %r12, %r15
    leaq (%r15,%rbx), %r12
    cmpq %rax, %r12
    jbe .Ldiv_word_lower_pair_correct
.Ldiv_word_lower_pair_store:
    movq %rdx, (%rdi,%r9,8)
    movq %r15, %rdx
    decq %r9
.Ldiv_word_lower_second:
    movq %r13, %r15
    shldq %cl, %r14, %r15
    movq %r14, %r13
    movq -16(%rsi,%r9,8), %r14
    movq %rdx, %r12
    movq %rdx, %rax
    mulq %r11
    addq %r15, %rax
    adcq %r12, %rdx
    movq %rdx, %r12
    imulq %r8, %r12
    subq %r12, %r15
    leaq (%r15,%rbx), %r12
    cmpq %rax, %r12
    jbe .Ldiv_word_lower_second_correct
.Ldiv_word_lower_second_store:
    movq %rdx, (%rdi,%r9,8)
    movq %r15, %rdx
    decq %r9
    cmpq $1, %r9
    ja .Ldiv_word_lower_loop
    movq %r13, %r15
    shldq %cl, %r14, %r15
    movq %rdx, %r12
    movq %rdx, %rax
    mulq %r11
    addq %r15, %rax
    adcq %r12, %rdx
    movq %rdx, %r12
    imulq %r8, %r12
    subq %r12, %r15
    leaq (%r15,%rbx), %r12
    cmpq %rax, %r12
    jbe .Ldiv_word_lower_penultimate_correct
.Ldiv_word_lower_penultimate_store:
    movq %rdx, 8(%rdi)
    movq %r15, %rdx
    movq %r14, %r15
    shlq %cl, %r15
    movq %rdx, %r12
    movq %rdx, %rax
    mulq %r11
    addq %r15, %rax
    adcq %r12, %rdx
    movq %rdx, %r12
    imulq %r8, %r12
    subq %r12, %r15
    leaq (%r15,%rbx), %r12
    cmpq %rax, %r12
    jbe .Ldiv_word_lower_last_correct
.Ldiv_word_lower_last_store:
    movq %rdx, (%rdi)
    movq %r15, %rdx
    jmp .Ldiv_word_lower_complete
.p2align 4
.Ldiv_word_lower_normalised_loop:
    decq %r9
    movq (%rsi,%r9,8), %r15
    movq %rdx, %r12
    movq %rdx, %rax
    mulq %r11
    addq %r15, %rax
    adcq %r12, %rdx
    movq %rdx, %r12
    imulq %r8, %r12
    subq %r12, %r15
    leaq (%r15,%rbx), %r12
    cmpq %rax, %r12
    jbe .Ldiv_word_lower_normalised_correct
.Ldiv_word_lower_normalised_store:
    movq %rdx, (%rdi,%r9,8)
    movq %r15, %rdx
    testq %r9, %r9
    jnz .Ldiv_word_lower_normalised_loop
.Ldiv_word_lower_complete:
    popq %rbx
    .cfi_adjust_cfa_offset -8
    .cfi_restore %rbx
    jmp .Ldiv_word_complete
    .cfi_restore_state
    .cfi_remember_state
    .cfi_def_cfa_offset 48
    .cfi_offset %rbx, -48
.Ldiv_word_lower_pair_correct:
    incq %rdx
    movq %r12, %r15
    jmp .Ldiv_word_lower_pair_store
.Ldiv_word_lower_second_correct:
    incq %rdx
    movq %r12, %r15
    jmp .Ldiv_word_lower_second_store
.Ldiv_word_lower_penultimate_correct:
    incq %rdx
    movq %r12, %r15
    jmp .Ldiv_word_lower_penultimate_store
.Ldiv_word_lower_last_correct:
    incq %rdx
    movq %r12, %r15
    jmp .Ldiv_word_lower_last_store
.Ldiv_word_lower_normalised_correct:
    incq %rdx
    movq %r12, %r15
    jmp .Ldiv_word_lower_normalised_store
    .cfi_restore_state
/* Lend the already computed repeated inverse to the shared complete C pair
 * loop. Only an odd original prefix needs another DIV; non-repeated divisors
 * never enter this hand-off. The descriptor and all inputs remain borrowed. */
.Ldiv_word_repeated_pairs:
    .cfi_remember_state
    subq $40, %rsp
    .cfi_adjust_cfa_offset 40
    movq %r8, (%rsp)
    movq %r11, 8(%rsp)
    movq %r11, 16(%rsp)
    movq %rcx, 24(%rsp)
    testb $1, %r9b
    jz .Ldiv_word_repeated_call
    movq %r8, %r11
    shrq %cl, %r11
    decq %r9
    movq (%rsi,%r9,8), %rax
    movq %r15, %rdx
    divq %r11
    movq %rax, (%rdi,%r9,8)
    movq %rdx, %r15
.Ldiv_word_repeated_call:
    movq %r9, %rcx
    movq %r10, %rdx
    movq %r15, %r8
    movq %rsp, %r9
    call numz_divide_prepared_pairs@PLT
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
    ret
    .cfi_restore_state
/* For D=B-c, 1<=c<=2^32, write T=nh*c+n0=e*B+t. Then
 * N=(nh+e)*D+(t+e*c). Here e<=c, q=nh+e is a lower bound,
 * and c<2^32 gives R<B+c^2<2D. At c=2^32, e<=c-1:
 * e=c-1 forces t<=D-1, giving R<=2D-1; otherwise e<=c-2
 * also gives R<=B-1+(c-2)*c=2D-1. Thus e*c fits one word
 * and one correction suffices, including a carry from t+e*c.
 * Unlike the generic inverse, no overestimate occurs. */
.Ldiv_word_near_ready:
    /* At c=2^32 the exact inverse is c+1, with residue c-1.
     * Its lower-estimate error is below2c/D<1. Using that inverse
     * avoids the direct c recurrence's frequent endpoint corrections. */
    testl %r11d, %r11d
    jnz .Ldiv_word_near_stream
    incq %r11
    jmp .Ldiv_word_lower_ready
.Ldiv_word_near_stream:
    movq %r15, %rdx
    testl %ecx, %ecx
    jz .Ldiv_word_near_normalised_loop
    movq -8(%rsi,%r9,8), %r13
    movq -16(%rsi,%r9,8), %r14
    shldq %cl, %r13, %rdx
    decq %r9
    testb $1, %r9b
    jz .Ldiv_word_near_second
.p2align 4
.Ldiv_word_near_loop:
    movq %r13, %r15
    shldq %cl, %r14, %r15
    movq %r14, %r13
    movq -16(%rsi,%r9,8), %r14
    movq %rdx, %r12
    movq %rdx, %rax
    mulq %r11
    addq %r15, %rax
    adcq $0, %rdx
    addq %rdx, %r12
    imulq %r11, %rdx
    addq %rdx, %rax
    jc .Ldiv_word_near_pair_correct
    cmpq %r8, %rax
    jae .Ldiv_word_near_pair_correct
.Ldiv_word_near_pair_store:
    movq %r12, (%rdi,%r9,8)
    movq %rax, %rdx
    decq %r9
.Ldiv_word_near_second:
    movq %r13, %r15
    shldq %cl, %r14, %r15
    movq %r14, %r13
    movq -16(%rsi,%r9,8), %r14
    movq %rdx, %r12
    movq %rdx, %rax
    mulq %r11
    addq %r15, %rax
    adcq $0, %rdx
    addq %rdx, %r12
    imulq %r11, %rdx
    addq %rdx, %rax
    jc .Ldiv_word_near_second_correct
    cmpq %r8, %rax
    jae .Ldiv_word_near_second_correct
.Ldiv_word_near_second_store:
    movq %r12, (%rdi,%r9,8)
    movq %rax, %rdx
    decq %r9
    cmpq $1, %r9
    ja .Ldiv_word_near_loop
    movq %r13, %r15
    shldq %cl, %r14, %r15
    movq %rdx, %r12
    movq %rdx, %rax
    mulq %r11
    addq %r15, %rax
    adcq $0, %rdx
    addq %rdx, %r12
    imulq %r11, %rdx
    addq %rdx, %rax
    jc .Ldiv_word_near_penultimate_correct
    cmpq %r8, %rax
    jae .Ldiv_word_near_penultimate_correct
.Ldiv_word_near_penultimate_store:
    movq %r12, 8(%rdi)
    movq %rax, %rdx
    movq %r14, %r15
    shlq %cl, %r15
    movq %rdx, %r12
    movq %rdx, %rax
    mulq %r11
    addq %r15, %rax
    adcq $0, %rdx
    addq %rdx, %r12
    imulq %r11, %rdx
    addq %rdx, %rax
    jc .Ldiv_word_near_last_correct
    cmpq %r8, %rax
    jae .Ldiv_word_near_last_correct
.Ldiv_word_near_last_store:
    movq %r12, (%rdi)
    movq %rax, %rdx
    jmp .Ldiv_word_complete
.p2align 4
.Ldiv_word_near_normalised_loop:
    decq %r9
    movq %rdx, %r12
    movq %rdx, %rax
    mulq %r11
    addq (%rsi,%r9,8), %rax
    adcq $0, %rdx
    addq %rdx, %r12
    imulq %r11, %rdx
    addq %rdx, %rax
    jc .Ldiv_word_near_normalised_correct
    cmpq %r8, %rax
    jae .Ldiv_word_near_normalised_correct
.Ldiv_word_near_normalised_store:
    movq %r12, (%rdi,%r9,8)
    movq %rax, %rdx
    testq %r9, %r9
    jnz .Ldiv_word_near_normalised_loop
    jmp .Ldiv_word_complete
.Ldiv_word_near_pair_correct:
    incq %r12
    subq %r8, %rax
    jmp .Ldiv_word_near_pair_store
.Ldiv_word_near_second_correct:
    incq %r12
    subq %r8, %rax
    jmp .Ldiv_word_near_second_store
.Ldiv_word_near_penultimate_correct:
    incq %r12
    subq %r8, %rax
    jmp .Ldiv_word_near_penultimate_store
.Ldiv_word_near_last_correct:
    incq %r12
    subq %r8, %rax
    jmp .Ldiv_word_near_last_store
.Ldiv_word_near_normalised_correct:
    incq %r12
    subq %r8, %rax
    jmp .Ldiv_word_near_normalised_store
.Ldiv_word_power_two:
    .cfi_def_cfa_offset 8
    .cfi_restore %r12
    .cfi_restore %r13
    .cfi_restore %r14
    .cfi_restore %r15
    /* The consumed prefix already has its final quotient digit. Keep its
     * remainder as the final upper shift source. Overlapping read windows
     * form two quotient digits per SSE2 packet, travelling low to high so
     * an exact alias never overwrites unread higher original digits. */
    movq %rdx, %r11
    movq (%rsi), %rdx
    andq %r8, %rdx
    bsrq %rcx, %rcx
    movq %rcx, %xmm2
    movl $64, %eax
    subq %rcx, %rax
    movq %rax, %xmm3
    xorl %r8d, %r8d
    subq $2, %r9
.p2align 4
.Ldiv_word_power_loop:
    movdqu (%rsi,%r8,8), %xmm0
    movdqu 8(%rsi,%r8,8), %xmm1
    psrlq %xmm2, %xmm0
    psllq %xmm3, %xmm1
    por %xmm1, %xmm0
    movdqu %xmm0, (%rdi,%r8,8)
    addq $2, %r8
    cmpq %r9, %r8
    jb .Ldiv_word_power_loop
    incq %r9
    cmpq %r9, %r8
    jae .Ldiv_word_power_last
    movq (%rsi,%r8,8), %rax
    movq 8(%rsi,%r8,8), %r9
    shrdq %cl, %r9, %rax
    movq %rax, (%rdi,%r8,8)
    incq %r8
.Ldiv_word_power_last:
    movq (%rsi,%r8,8), %rax
    shrdq %cl, %r11, %rax
    movq %rax, (%rdi,%r8,8)
    jmp .Ldiv_word_finish
    .cfi_endproc
.size numz_words_div_word, .-numz_words_div_word

.section .note.GNU-stack,"",@progbits

/* Fixed balanced products avoid row setup and repeated intermediate output traffic. */
.section .rodata
.p2align 2
.Lmul_medium_table:
    .long .Lmul_fixed_10_10 - .Lmul_medium_table
    .long .Lmul_fixed_11_11 - .Lmul_medium_table
    .long .Lmul_fixed_12_12 - .Lmul_medium_table
    .long .Lmul_fixed_13_13 - .Lmul_medium_table
    .long .Lmul_fixed_14_14 - .Lmul_medium_table
    .long .Lmul_fixed_15_15 - .Lmul_medium_table
.text
.p2align 6
.type .Lmul_fixed_10_10, @function
.Lmul_fixed_10_10:
    .cfi_startproc
    endbr64
    movq %rcx, %r8
    movq (%r8), %r11
    xorl %ecx, %ecx
    xorl %r10d, %r10d
    movq 0(%rsi), %rax
    mulq %r11
    movq %rax, 0(%rdi)
    movq %rdx, %r9
    movq 0(%rsi), %rax
    mulq 8(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 8(%rsi), %rax
    mulq %r11
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq %r9, 8(%rdi)
    xorq %r9, %r9
    movq 0(%rsi), %rax
    mulq 16(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 8(%rsi), %rax
    mulq 8(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 16(%rsi), %rax
    mulq %r11
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq %r10, 16(%rdi)
    xorq %r10, %r10
    movq 0(%rsi), %rax
    mulq 24(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 8(%rsi), %rax
    mulq 16(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 16(%rsi), %rax
    mulq 8(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 24(%rsi), %rax
    mulq %r11
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq %rcx, 24(%rdi)
    xorq %rcx, %rcx
    movq 0(%rsi), %rax
    mulq 32(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 8(%rsi), %rax
    mulq 24(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 16(%rsi), %rax
    mulq 16(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 24(%rsi), %rax
    mulq 8(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 32(%rsi), %rax
    mulq %r11
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq %r9, 32(%rdi)
    xorq %r9, %r9
    movq 0(%rsi), %rax
    mulq 40(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 8(%rsi), %rax
    mulq 32(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 16(%rsi), %rax
    mulq 24(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 24(%rsi), %rax
    mulq 16(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 32(%rsi), %rax
    mulq 8(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 40(%rsi), %rax
    mulq %r11
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq %r10, 40(%rdi)
    xorq %r10, %r10
    movq 0(%rsi), %rax
    mulq 48(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 8(%rsi), %rax
    mulq 40(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 16(%rsi), %rax
    mulq 32(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 24(%rsi), %rax
    mulq 24(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 32(%rsi), %rax
    mulq 16(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 40(%rsi), %rax
    mulq 8(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 48(%rsi), %rax
    mulq %r11
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq %rcx, 48(%rdi)
    xorq %rcx, %rcx
    movq 0(%rsi), %rax
    mulq 56(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 8(%rsi), %rax
    mulq 48(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 16(%rsi), %rax
    mulq 40(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 24(%rsi), %rax
    mulq 32(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 32(%rsi), %rax
    mulq 24(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 40(%rsi), %rax
    mulq 16(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 48(%rsi), %rax
    mulq 8(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 56(%rsi), %rax
    mulq %r11
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq %r9, 56(%rdi)
    xorq %r9, %r9
    movq 0(%rsi), %rax
    mulq 64(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 8(%rsi), %rax
    mulq 56(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 16(%rsi), %rax
    mulq 48(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 24(%rsi), %rax
    mulq 40(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 32(%rsi), %rax
    mulq 32(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 40(%rsi), %rax
    mulq 24(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 48(%rsi), %rax
    mulq 16(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 56(%rsi), %rax
    mulq 8(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 64(%rsi), %rax
    mulq %r11
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq %r10, 64(%rdi)
    xorq %r10, %r10
    movq 0(%rsi), %rax
    mulq 72(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 8(%rsi), %rax
    mulq 64(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 16(%rsi), %rax
    mulq 56(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 24(%rsi), %rax
    mulq 48(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 32(%rsi), %rax
    mulq 40(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 40(%rsi), %rax
    mulq 32(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 48(%rsi), %rax
    mulq 24(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 56(%rsi), %rax
    mulq 16(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 64(%rsi), %rax
    mulq 8(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 72(%rsi), %rax
    mulq %r11
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq %rcx, 72(%rdi)
    xorq %rcx, %rcx
    movq 8(%rsi), %rax
    mulq 72(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 16(%rsi), %rax
    mulq 64(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 24(%rsi), %rax
    mulq 56(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 32(%rsi), %rax
    mulq 48(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 40(%rsi), %rax
    mulq 40(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 48(%rsi), %rax
    mulq 32(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 56(%rsi), %rax
    mulq 24(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 64(%rsi), %rax
    mulq 16(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 72(%rsi), %rax
    mulq 8(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq %r9, 80(%rdi)
    xorq %r9, %r9
    movq 16(%rsi), %rax
    mulq 72(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 24(%rsi), %rax
    mulq 64(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 32(%rsi), %rax
    mulq 56(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 40(%rsi), %rax
    mulq 48(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 48(%rsi), %rax
    mulq 40(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 56(%rsi), %rax
    mulq 32(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 64(%rsi), %rax
    mulq 24(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 72(%rsi), %rax
    mulq 16(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq %r10, 88(%rdi)
    xorq %r10, %r10
    movq 24(%rsi), %rax
    mulq 72(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 32(%rsi), %rax
    mulq 64(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 40(%rsi), %rax
    mulq 56(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 48(%rsi), %rax
    mulq 48(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 56(%rsi), %rax
    mulq 40(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 64(%rsi), %rax
    mulq 32(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 72(%rsi), %rax
    mulq 24(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq %rcx, 96(%rdi)
    xorq %rcx, %rcx
    movq 32(%rsi), %rax
    mulq 72(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 40(%rsi), %rax
    mulq 64(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 48(%rsi), %rax
    mulq 56(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 56(%rsi), %rax
    mulq 48(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 64(%rsi), %rax
    mulq 40(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 72(%rsi), %rax
    mulq 32(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq %r9, 104(%rdi)
    xorq %r9, %r9
    movq 40(%rsi), %rax
    mulq 72(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 48(%rsi), %rax
    mulq 64(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 56(%rsi), %rax
    mulq 56(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 64(%rsi), %rax
    mulq 48(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 72(%rsi), %rax
    mulq 40(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq %r10, 112(%rdi)
    xorq %r10, %r10
    movq 48(%rsi), %rax
    mulq 72(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 56(%rsi), %rax
    mulq 64(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 64(%rsi), %rax
    mulq 56(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 72(%rsi), %rax
    mulq 48(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq %rcx, 120(%rdi)
    xorq %rcx, %rcx
    movq 56(%rsi), %rax
    mulq 72(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 64(%rsi), %rax
    mulq 64(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 72(%rsi), %rax
    mulq 56(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq %r9, 128(%rdi)
    xorq %r9, %r9
    movq 64(%rsi), %rax
    mulq 72(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 72(%rsi), %rax
    mulq 64(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq %r10, 136(%rdi)
    xorq %r10, %r10
    movq 72(%rsi), %rax
    mulq 72(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq %rcx, 144(%rdi)
    movq %r9, 152(%rdi)
    movq %r9, %rax
    ret
    .cfi_endproc
.size .Lmul_fixed_10_10, .-.Lmul_fixed_10_10
.p2align 6
.type .Lmul_fixed_11_11, @function
.Lmul_fixed_11_11:
    .cfi_startproc
    endbr64
    movq %rcx, %r8
    movq (%r8), %r11
    xorl %ecx, %ecx
    xorl %r10d, %r10d
    movq 0(%rsi), %rax
    mulq %r11
    movq %rax, 0(%rdi)
    movq %rdx, %r9
    movq 0(%rsi), %rax
    mulq 8(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 8(%rsi), %rax
    mulq %r11
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq %r9, 8(%rdi)
    xorq %r9, %r9
    movq 0(%rsi), %rax
    mulq 16(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 8(%rsi), %rax
    mulq 8(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 16(%rsi), %rax
    mulq %r11
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq %r10, 16(%rdi)
    xorq %r10, %r10
    movq 0(%rsi), %rax
    mulq 24(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 8(%rsi), %rax
    mulq 16(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 16(%rsi), %rax
    mulq 8(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 24(%rsi), %rax
    mulq %r11
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq %rcx, 24(%rdi)
    xorq %rcx, %rcx
    movq 0(%rsi), %rax
    mulq 32(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 8(%rsi), %rax
    mulq 24(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 16(%rsi), %rax
    mulq 16(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 24(%rsi), %rax
    mulq 8(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 32(%rsi), %rax
    mulq %r11
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq %r9, 32(%rdi)
    xorq %r9, %r9
    movq 0(%rsi), %rax
    mulq 40(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 8(%rsi), %rax
    mulq 32(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 16(%rsi), %rax
    mulq 24(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 24(%rsi), %rax
    mulq 16(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 32(%rsi), %rax
    mulq 8(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 40(%rsi), %rax
    mulq %r11
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq %r10, 40(%rdi)
    xorq %r10, %r10
    movq 0(%rsi), %rax
    mulq 48(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 8(%rsi), %rax
    mulq 40(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 16(%rsi), %rax
    mulq 32(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 24(%rsi), %rax
    mulq 24(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 32(%rsi), %rax
    mulq 16(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 40(%rsi), %rax
    mulq 8(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 48(%rsi), %rax
    mulq %r11
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq %rcx, 48(%rdi)
    xorq %rcx, %rcx
    movq 0(%rsi), %rax
    mulq 56(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 8(%rsi), %rax
    mulq 48(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 16(%rsi), %rax
    mulq 40(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 24(%rsi), %rax
    mulq 32(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 32(%rsi), %rax
    mulq 24(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 40(%rsi), %rax
    mulq 16(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 48(%rsi), %rax
    mulq 8(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 56(%rsi), %rax
    mulq %r11
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq %r9, 56(%rdi)
    xorq %r9, %r9
    movq 0(%rsi), %rax
    mulq 64(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 8(%rsi), %rax
    mulq 56(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 16(%rsi), %rax
    mulq 48(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 24(%rsi), %rax
    mulq 40(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 32(%rsi), %rax
    mulq 32(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 40(%rsi), %rax
    mulq 24(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 48(%rsi), %rax
    mulq 16(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 56(%rsi), %rax
    mulq 8(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 64(%rsi), %rax
    mulq %r11
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq %r10, 64(%rdi)
    xorq %r10, %r10
    movq 0(%rsi), %rax
    mulq 72(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 8(%rsi), %rax
    mulq 64(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 16(%rsi), %rax
    mulq 56(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 24(%rsi), %rax
    mulq 48(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 32(%rsi), %rax
    mulq 40(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 40(%rsi), %rax
    mulq 32(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 48(%rsi), %rax
    mulq 24(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 56(%rsi), %rax
    mulq 16(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 64(%rsi), %rax
    mulq 8(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 72(%rsi), %rax
    mulq %r11
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq %rcx, 72(%rdi)
    xorq %rcx, %rcx
    movq 0(%rsi), %rax
    mulq 80(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 8(%rsi), %rax
    mulq 72(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 16(%rsi), %rax
    mulq 64(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 24(%rsi), %rax
    mulq 56(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 32(%rsi), %rax
    mulq 48(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 40(%rsi), %rax
    mulq 40(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 48(%rsi), %rax
    mulq 32(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 56(%rsi), %rax
    mulq 24(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 64(%rsi), %rax
    mulq 16(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 72(%rsi), %rax
    mulq 8(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 80(%rsi), %rax
    mulq %r11
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq %r9, 80(%rdi)
    xorq %r9, %r9
    movq 8(%rsi), %rax
    mulq 80(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 16(%rsi), %rax
    mulq 72(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 24(%rsi), %rax
    mulq 64(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 32(%rsi), %rax
    mulq 56(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 40(%rsi), %rax
    mulq 48(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 48(%rsi), %rax
    mulq 40(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 56(%rsi), %rax
    mulq 32(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 64(%rsi), %rax
    mulq 24(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 72(%rsi), %rax
    mulq 16(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 80(%rsi), %rax
    mulq 8(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq %r10, 88(%rdi)
    xorq %r10, %r10
    movq 16(%rsi), %rax
    mulq 80(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 24(%rsi), %rax
    mulq 72(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 32(%rsi), %rax
    mulq 64(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 40(%rsi), %rax
    mulq 56(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 48(%rsi), %rax
    mulq 48(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 56(%rsi), %rax
    mulq 40(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 64(%rsi), %rax
    mulq 32(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 72(%rsi), %rax
    mulq 24(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 80(%rsi), %rax
    mulq 16(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq %rcx, 96(%rdi)
    xorq %rcx, %rcx
    movq 24(%rsi), %rax
    mulq 80(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 32(%rsi), %rax
    mulq 72(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 40(%rsi), %rax
    mulq 64(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 48(%rsi), %rax
    mulq 56(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 56(%rsi), %rax
    mulq 48(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 64(%rsi), %rax
    mulq 40(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 72(%rsi), %rax
    mulq 32(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 80(%rsi), %rax
    mulq 24(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq %r9, 104(%rdi)
    xorq %r9, %r9
    movq 32(%rsi), %rax
    mulq 80(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 40(%rsi), %rax
    mulq 72(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 48(%rsi), %rax
    mulq 64(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 56(%rsi), %rax
    mulq 56(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 64(%rsi), %rax
    mulq 48(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 72(%rsi), %rax
    mulq 40(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 80(%rsi), %rax
    mulq 32(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq %r10, 112(%rdi)
    xorq %r10, %r10
    movq 40(%rsi), %rax
    mulq 80(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 48(%rsi), %rax
    mulq 72(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 56(%rsi), %rax
    mulq 64(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 64(%rsi), %rax
    mulq 56(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 72(%rsi), %rax
    mulq 48(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 80(%rsi), %rax
    mulq 40(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq %rcx, 120(%rdi)
    xorq %rcx, %rcx
    movq 48(%rsi), %rax
    mulq 80(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 56(%rsi), %rax
    mulq 72(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 64(%rsi), %rax
    mulq 64(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 72(%rsi), %rax
    mulq 56(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 80(%rsi), %rax
    mulq 48(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq %r9, 128(%rdi)
    xorq %r9, %r9
    movq 56(%rsi), %rax
    mulq 80(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 64(%rsi), %rax
    mulq 72(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 72(%rsi), %rax
    mulq 64(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 80(%rsi), %rax
    mulq 56(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq %r10, 136(%rdi)
    xorq %r10, %r10
    movq 64(%rsi), %rax
    mulq 80(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 72(%rsi), %rax
    mulq 72(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 80(%rsi), %rax
    mulq 64(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq %rcx, 144(%rdi)
    xorq %rcx, %rcx
    movq 72(%rsi), %rax
    mulq 80(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 80(%rsi), %rax
    mulq 72(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq %r9, 152(%rdi)
    xorq %r9, %r9
    movq 80(%rsi), %rax
    mulq 80(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq %r10, 160(%rdi)
    movq %rcx, 168(%rdi)
    movq %rcx, %rax
    ret
    .cfi_endproc
.size .Lmul_fixed_11_11, .-.Lmul_fixed_11_11
.p2align 6
.type .Lmul_fixed_12_12, @function
.Lmul_fixed_12_12:
    .cfi_startproc
    endbr64
    movq %rcx, %r8
    movq (%r8), %r11
    xorl %ecx, %ecx
    xorl %r10d, %r10d
    movq 0(%rsi), %rax
    mulq %r11
    movq %rax, 0(%rdi)
    movq %rdx, %r9
    movq 0(%rsi), %rax
    mulq 8(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 8(%rsi), %rax
    mulq %r11
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq %r9, 8(%rdi)
    xorq %r9, %r9
    movq 0(%rsi), %rax
    mulq 16(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 8(%rsi), %rax
    mulq 8(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 16(%rsi), %rax
    mulq %r11
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq %r10, 16(%rdi)
    xorq %r10, %r10
    movq 0(%rsi), %rax
    mulq 24(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 8(%rsi), %rax
    mulq 16(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 16(%rsi), %rax
    mulq 8(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 24(%rsi), %rax
    mulq %r11
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq %rcx, 24(%rdi)
    xorq %rcx, %rcx
    movq 0(%rsi), %rax
    mulq 32(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 8(%rsi), %rax
    mulq 24(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 16(%rsi), %rax
    mulq 16(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 24(%rsi), %rax
    mulq 8(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 32(%rsi), %rax
    mulq %r11
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq %r9, 32(%rdi)
    xorq %r9, %r9
    movq 0(%rsi), %rax
    mulq 40(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 8(%rsi), %rax
    mulq 32(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 16(%rsi), %rax
    mulq 24(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 24(%rsi), %rax
    mulq 16(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 32(%rsi), %rax
    mulq 8(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 40(%rsi), %rax
    mulq %r11
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq %r10, 40(%rdi)
    xorq %r10, %r10
    movq 0(%rsi), %rax
    mulq 48(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 8(%rsi), %rax
    mulq 40(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 16(%rsi), %rax
    mulq 32(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 24(%rsi), %rax
    mulq 24(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 32(%rsi), %rax
    mulq 16(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 40(%rsi), %rax
    mulq 8(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 48(%rsi), %rax
    mulq %r11
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq %rcx, 48(%rdi)
    xorq %rcx, %rcx
    movq 0(%rsi), %rax
    mulq 56(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 8(%rsi), %rax
    mulq 48(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 16(%rsi), %rax
    mulq 40(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 24(%rsi), %rax
    mulq 32(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 32(%rsi), %rax
    mulq 24(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 40(%rsi), %rax
    mulq 16(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 48(%rsi), %rax
    mulq 8(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 56(%rsi), %rax
    mulq %r11
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq %r9, 56(%rdi)
    xorq %r9, %r9
    movq 0(%rsi), %rax
    mulq 64(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 8(%rsi), %rax
    mulq 56(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 16(%rsi), %rax
    mulq 48(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 24(%rsi), %rax
    mulq 40(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 32(%rsi), %rax
    mulq 32(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 40(%rsi), %rax
    mulq 24(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 48(%rsi), %rax
    mulq 16(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 56(%rsi), %rax
    mulq 8(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 64(%rsi), %rax
    mulq %r11
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq %r10, 64(%rdi)
    xorq %r10, %r10
    movq 0(%rsi), %rax
    mulq 72(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 8(%rsi), %rax
    mulq 64(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 16(%rsi), %rax
    mulq 56(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 24(%rsi), %rax
    mulq 48(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 32(%rsi), %rax
    mulq 40(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 40(%rsi), %rax
    mulq 32(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 48(%rsi), %rax
    mulq 24(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 56(%rsi), %rax
    mulq 16(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 64(%rsi), %rax
    mulq 8(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 72(%rsi), %rax
    mulq %r11
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq %rcx, 72(%rdi)
    xorq %rcx, %rcx
    movq 0(%rsi), %rax
    mulq 80(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 8(%rsi), %rax
    mulq 72(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 16(%rsi), %rax
    mulq 64(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 24(%rsi), %rax
    mulq 56(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 32(%rsi), %rax
    mulq 48(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 40(%rsi), %rax
    mulq 40(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 48(%rsi), %rax
    mulq 32(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 56(%rsi), %rax
    mulq 24(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 64(%rsi), %rax
    mulq 16(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 72(%rsi), %rax
    mulq 8(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 80(%rsi), %rax
    mulq %r11
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq %r9, 80(%rdi)
    xorq %r9, %r9
    movq 0(%rsi), %rax
    mulq 88(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 8(%rsi), %rax
    mulq 80(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 16(%rsi), %rax
    mulq 72(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 24(%rsi), %rax
    mulq 64(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 32(%rsi), %rax
    mulq 56(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 40(%rsi), %rax
    mulq 48(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 48(%rsi), %rax
    mulq 40(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 56(%rsi), %rax
    mulq 32(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 64(%rsi), %rax
    mulq 24(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 72(%rsi), %rax
    mulq 16(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 80(%rsi), %rax
    mulq 8(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 88(%rsi), %rax
    mulq %r11
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq %r10, 88(%rdi)
    xorq %r10, %r10
    movq 8(%rsi), %rax
    mulq 88(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 16(%rsi), %rax
    mulq 80(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 24(%rsi), %rax
    mulq 72(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 32(%rsi), %rax
    mulq 64(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 40(%rsi), %rax
    mulq 56(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 48(%rsi), %rax
    mulq 48(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 56(%rsi), %rax
    mulq 40(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 64(%rsi), %rax
    mulq 32(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 72(%rsi), %rax
    mulq 24(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 80(%rsi), %rax
    mulq 16(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 88(%rsi), %rax
    mulq 8(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq %rcx, 96(%rdi)
    xorq %rcx, %rcx
    movq 16(%rsi), %rax
    mulq 88(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 24(%rsi), %rax
    mulq 80(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 32(%rsi), %rax
    mulq 72(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 40(%rsi), %rax
    mulq 64(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 48(%rsi), %rax
    mulq 56(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 56(%rsi), %rax
    mulq 48(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 64(%rsi), %rax
    mulq 40(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 72(%rsi), %rax
    mulq 32(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 80(%rsi), %rax
    mulq 24(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 88(%rsi), %rax
    mulq 16(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq %r9, 104(%rdi)
    xorq %r9, %r9
    movq 24(%rsi), %rax
    mulq 88(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 32(%rsi), %rax
    mulq 80(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 40(%rsi), %rax
    mulq 72(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 48(%rsi), %rax
    mulq 64(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 56(%rsi), %rax
    mulq 56(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 64(%rsi), %rax
    mulq 48(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 72(%rsi), %rax
    mulq 40(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 80(%rsi), %rax
    mulq 32(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 88(%rsi), %rax
    mulq 24(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq %r10, 112(%rdi)
    xorq %r10, %r10
    movq 32(%rsi), %rax
    mulq 88(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 40(%rsi), %rax
    mulq 80(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 48(%rsi), %rax
    mulq 72(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 56(%rsi), %rax
    mulq 64(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 64(%rsi), %rax
    mulq 56(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 72(%rsi), %rax
    mulq 48(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 80(%rsi), %rax
    mulq 40(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 88(%rsi), %rax
    mulq 32(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq %rcx, 120(%rdi)
    xorq %rcx, %rcx
    movq 40(%rsi), %rax
    mulq 88(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 48(%rsi), %rax
    mulq 80(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 56(%rsi), %rax
    mulq 72(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 64(%rsi), %rax
    mulq 64(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 72(%rsi), %rax
    mulq 56(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 80(%rsi), %rax
    mulq 48(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 88(%rsi), %rax
    mulq 40(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq %r9, 128(%rdi)
    xorq %r9, %r9
    movq 48(%rsi), %rax
    mulq 88(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 56(%rsi), %rax
    mulq 80(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 64(%rsi), %rax
    mulq 72(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 72(%rsi), %rax
    mulq 64(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 80(%rsi), %rax
    mulq 56(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 88(%rsi), %rax
    mulq 48(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq %r10, 136(%rdi)
    xorq %r10, %r10
    movq 56(%rsi), %rax
    mulq 88(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 64(%rsi), %rax
    mulq 80(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 72(%rsi), %rax
    mulq 72(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 80(%rsi), %rax
    mulq 64(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 88(%rsi), %rax
    mulq 56(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq %rcx, 144(%rdi)
    xorq %rcx, %rcx
    movq 64(%rsi), %rax
    mulq 88(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 72(%rsi), %rax
    mulq 80(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 80(%rsi), %rax
    mulq 72(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 88(%rsi), %rax
    mulq 64(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq %r9, 152(%rdi)
    xorq %r9, %r9
    movq 72(%rsi), %rax
    mulq 88(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 80(%rsi), %rax
    mulq 80(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 88(%rsi), %rax
    mulq 72(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq %r10, 160(%rdi)
    xorq %r10, %r10
    movq 80(%rsi), %rax
    mulq 88(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 88(%rsi), %rax
    mulq 80(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq %rcx, 168(%rdi)
    xorq %rcx, %rcx
    movq 88(%rsi), %rax
    mulq 88(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq %r9, 176(%rdi)
    movq %r10, 184(%rdi)
    movq %r10, %rax
    ret
    .cfi_endproc
.size .Lmul_fixed_12_12, .-.Lmul_fixed_12_12

/* The wider balanced base cases share the same three-word column invariant. */
.p2align 6
.type .Lmul_fixed_13_13, @function
.Lmul_fixed_13_13:
    .cfi_startproc
    endbr64
    movq %rcx, %r8
    movq (%r8), %r11
    xorl %ecx, %ecx
    xorl %r10d, %r10d
    movq 0(%rsi), %rax
    mulq %r11
    movq %rax, 0(%rdi)
    movq %rdx, %r9
    movq 0(%rsi), %rax
    mulq 8(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 8(%rsi), %rax
    mulq %r11
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq %r9, 8(%rdi)
    xorq %r9, %r9
    movq 0(%rsi), %rax
    mulq 16(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 8(%rsi), %rax
    mulq 8(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 16(%rsi), %rax
    mulq %r11
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq %r10, 16(%rdi)
    xorq %r10, %r10
    movq 0(%rsi), %rax
    mulq 24(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 8(%rsi), %rax
    mulq 16(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 16(%rsi), %rax
    mulq 8(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 24(%rsi), %rax
    mulq %r11
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq %rcx, 24(%rdi)
    xorq %rcx, %rcx
    movq 0(%rsi), %rax
    mulq 32(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 8(%rsi), %rax
    mulq 24(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 16(%rsi), %rax
    mulq 16(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 24(%rsi), %rax
    mulq 8(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 32(%rsi), %rax
    mulq %r11
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq %r9, 32(%rdi)
    xorq %r9, %r9
    movq 0(%rsi), %rax
    mulq 40(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 8(%rsi), %rax
    mulq 32(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 16(%rsi), %rax
    mulq 24(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 24(%rsi), %rax
    mulq 16(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 32(%rsi), %rax
    mulq 8(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 40(%rsi), %rax
    mulq %r11
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq %r10, 40(%rdi)
    xorq %r10, %r10
    movq 0(%rsi), %rax
    mulq 48(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 8(%rsi), %rax
    mulq 40(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 16(%rsi), %rax
    mulq 32(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 24(%rsi), %rax
    mulq 24(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 32(%rsi), %rax
    mulq 16(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 40(%rsi), %rax
    mulq 8(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 48(%rsi), %rax
    mulq %r11
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq %rcx, 48(%rdi)
    xorq %rcx, %rcx
    movq 0(%rsi), %rax
    mulq 56(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 8(%rsi), %rax
    mulq 48(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 16(%rsi), %rax
    mulq 40(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 24(%rsi), %rax
    mulq 32(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 32(%rsi), %rax
    mulq 24(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 40(%rsi), %rax
    mulq 16(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 48(%rsi), %rax
    mulq 8(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 56(%rsi), %rax
    mulq %r11
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq %r9, 56(%rdi)
    xorq %r9, %r9
    movq 0(%rsi), %rax
    mulq 64(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 8(%rsi), %rax
    mulq 56(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 16(%rsi), %rax
    mulq 48(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 24(%rsi), %rax
    mulq 40(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 32(%rsi), %rax
    mulq 32(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 40(%rsi), %rax
    mulq 24(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 48(%rsi), %rax
    mulq 16(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 56(%rsi), %rax
    mulq 8(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 64(%rsi), %rax
    mulq %r11
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq %r10, 64(%rdi)
    xorq %r10, %r10
    movq 0(%rsi), %rax
    mulq 72(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 8(%rsi), %rax
    mulq 64(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 16(%rsi), %rax
    mulq 56(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 24(%rsi), %rax
    mulq 48(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 32(%rsi), %rax
    mulq 40(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 40(%rsi), %rax
    mulq 32(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 48(%rsi), %rax
    mulq 24(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 56(%rsi), %rax
    mulq 16(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 64(%rsi), %rax
    mulq 8(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 72(%rsi), %rax
    mulq %r11
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq %rcx, 72(%rdi)
    xorq %rcx, %rcx
    movq 0(%rsi), %rax
    mulq 80(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 8(%rsi), %rax
    mulq 72(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 16(%rsi), %rax
    mulq 64(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 24(%rsi), %rax
    mulq 56(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 32(%rsi), %rax
    mulq 48(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 40(%rsi), %rax
    mulq 40(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 48(%rsi), %rax
    mulq 32(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 56(%rsi), %rax
    mulq 24(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 64(%rsi), %rax
    mulq 16(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 72(%rsi), %rax
    mulq 8(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 80(%rsi), %rax
    mulq %r11
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq %r9, 80(%rdi)
    xorq %r9, %r9
    movq 0(%rsi), %rax
    mulq 88(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 8(%rsi), %rax
    mulq 80(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 16(%rsi), %rax
    mulq 72(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 24(%rsi), %rax
    mulq 64(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 32(%rsi), %rax
    mulq 56(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 40(%rsi), %rax
    mulq 48(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 48(%rsi), %rax
    mulq 40(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 56(%rsi), %rax
    mulq 32(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 64(%rsi), %rax
    mulq 24(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 72(%rsi), %rax
    mulq 16(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 80(%rsi), %rax
    mulq 8(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 88(%rsi), %rax
    mulq %r11
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq %r10, 88(%rdi)
    xorq %r10, %r10
    movq 0(%rsi), %rax
    mulq 96(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 8(%rsi), %rax
    mulq 88(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 16(%rsi), %rax
    mulq 80(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 24(%rsi), %rax
    mulq 72(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 32(%rsi), %rax
    mulq 64(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 40(%rsi), %rax
    mulq 56(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 48(%rsi), %rax
    mulq 48(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 56(%rsi), %rax
    mulq 40(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 64(%rsi), %rax
    mulq 32(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 72(%rsi), %rax
    mulq 24(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 80(%rsi), %rax
    mulq 16(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 88(%rsi), %rax
    mulq 8(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 96(%rsi), %rax
    mulq %r11
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq %rcx, 96(%rdi)
    xorq %rcx, %rcx
    movq 8(%rsi), %rax
    mulq 96(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 16(%rsi), %rax
    mulq 88(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 24(%rsi), %rax
    mulq 80(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 32(%rsi), %rax
    mulq 72(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 40(%rsi), %rax
    mulq 64(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 48(%rsi), %rax
    mulq 56(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 56(%rsi), %rax
    mulq 48(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 64(%rsi), %rax
    mulq 40(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 72(%rsi), %rax
    mulq 32(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 80(%rsi), %rax
    mulq 24(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 88(%rsi), %rax
    mulq 16(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 96(%rsi), %rax
    mulq 8(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq %r9, 104(%rdi)
    xorq %r9, %r9
    movq 16(%rsi), %rax
    mulq 96(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 24(%rsi), %rax
    mulq 88(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 32(%rsi), %rax
    mulq 80(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 40(%rsi), %rax
    mulq 72(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 48(%rsi), %rax
    mulq 64(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 56(%rsi), %rax
    mulq 56(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 64(%rsi), %rax
    mulq 48(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 72(%rsi), %rax
    mulq 40(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 80(%rsi), %rax
    mulq 32(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 88(%rsi), %rax
    mulq 24(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 96(%rsi), %rax
    mulq 16(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq %r10, 112(%rdi)
    xorq %r10, %r10
    movq 24(%rsi), %rax
    mulq 96(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 32(%rsi), %rax
    mulq 88(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 40(%rsi), %rax
    mulq 80(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 48(%rsi), %rax
    mulq 72(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 56(%rsi), %rax
    mulq 64(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 64(%rsi), %rax
    mulq 56(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 72(%rsi), %rax
    mulq 48(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 80(%rsi), %rax
    mulq 40(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 88(%rsi), %rax
    mulq 32(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 96(%rsi), %rax
    mulq 24(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq %rcx, 120(%rdi)
    xorq %rcx, %rcx
    movq 32(%rsi), %rax
    mulq 96(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 40(%rsi), %rax
    mulq 88(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 48(%rsi), %rax
    mulq 80(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 56(%rsi), %rax
    mulq 72(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 64(%rsi), %rax
    mulq 64(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 72(%rsi), %rax
    mulq 56(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 80(%rsi), %rax
    mulq 48(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 88(%rsi), %rax
    mulq 40(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 96(%rsi), %rax
    mulq 32(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq %r9, 128(%rdi)
    xorq %r9, %r9
    movq 40(%rsi), %rax
    mulq 96(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 48(%rsi), %rax
    mulq 88(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 56(%rsi), %rax
    mulq 80(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 64(%rsi), %rax
    mulq 72(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 72(%rsi), %rax
    mulq 64(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 80(%rsi), %rax
    mulq 56(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 88(%rsi), %rax
    mulq 48(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 96(%rsi), %rax
    mulq 40(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq %r10, 136(%rdi)
    xorq %r10, %r10
    movq 48(%rsi), %rax
    mulq 96(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 56(%rsi), %rax
    mulq 88(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 64(%rsi), %rax
    mulq 80(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 72(%rsi), %rax
    mulq 72(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 80(%rsi), %rax
    mulq 64(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 88(%rsi), %rax
    mulq 56(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 96(%rsi), %rax
    mulq 48(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq %rcx, 144(%rdi)
    xorq %rcx, %rcx
    movq 56(%rsi), %rax
    mulq 96(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 64(%rsi), %rax
    mulq 88(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 72(%rsi), %rax
    mulq 80(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 80(%rsi), %rax
    mulq 72(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 88(%rsi), %rax
    mulq 64(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 96(%rsi), %rax
    mulq 56(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq %r9, 152(%rdi)
    xorq %r9, %r9
    movq 64(%rsi), %rax
    mulq 96(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 72(%rsi), %rax
    mulq 88(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 80(%rsi), %rax
    mulq 80(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 88(%rsi), %rax
    mulq 72(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 96(%rsi), %rax
    mulq 64(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq %r10, 160(%rdi)
    xorq %r10, %r10
    movq 72(%rsi), %rax
    mulq 96(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 80(%rsi), %rax
    mulq 88(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 88(%rsi), %rax
    mulq 80(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 96(%rsi), %rax
    mulq 72(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq %rcx, 168(%rdi)
    xorq %rcx, %rcx
    movq 80(%rsi), %rax
    mulq 96(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 88(%rsi), %rax
    mulq 88(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 96(%rsi), %rax
    mulq 80(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq %r9, 176(%rdi)
    xorq %r9, %r9
    movq 88(%rsi), %rax
    mulq 96(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 96(%rsi), %rax
    mulq 88(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq %r10, 184(%rdi)
    xorq %r10, %r10
    movq 96(%rsi), %rax
    mulq 96(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq %rcx, 192(%rdi)
    movq %r9, 200(%rdi)
    movq %r9, %rax
    ret
    .cfi_endproc
.size .Lmul_fixed_13_13, .-.Lmul_fixed_13_13
.p2align 6
.type .Lmul_fixed_14_14, @function
.Lmul_fixed_14_14:
    .cfi_startproc
    endbr64
    movq %rcx, %r8
    movq (%r8), %r11
    xorl %ecx, %ecx
    xorl %r10d, %r10d
    movq 0(%rsi), %rax
    mulq %r11
    movq %rax, 0(%rdi)
    movq %rdx, %r9
    movq 0(%rsi), %rax
    mulq 8(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 8(%rsi), %rax
    mulq %r11
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq %r9, 8(%rdi)
    xorq %r9, %r9
    movq 0(%rsi), %rax
    mulq 16(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 8(%rsi), %rax
    mulq 8(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 16(%rsi), %rax
    mulq %r11
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq %r10, 16(%rdi)
    xorq %r10, %r10
    movq 0(%rsi), %rax
    mulq 24(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 8(%rsi), %rax
    mulq 16(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 16(%rsi), %rax
    mulq 8(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 24(%rsi), %rax
    mulq %r11
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq %rcx, 24(%rdi)
    xorq %rcx, %rcx
    movq 0(%rsi), %rax
    mulq 32(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 8(%rsi), %rax
    mulq 24(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 16(%rsi), %rax
    mulq 16(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 24(%rsi), %rax
    mulq 8(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 32(%rsi), %rax
    mulq %r11
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq %r9, 32(%rdi)
    xorq %r9, %r9
    movq 0(%rsi), %rax
    mulq 40(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 8(%rsi), %rax
    mulq 32(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 16(%rsi), %rax
    mulq 24(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 24(%rsi), %rax
    mulq 16(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 32(%rsi), %rax
    mulq 8(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 40(%rsi), %rax
    mulq %r11
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq %r10, 40(%rdi)
    xorq %r10, %r10
    movq 0(%rsi), %rax
    mulq 48(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 8(%rsi), %rax
    mulq 40(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 16(%rsi), %rax
    mulq 32(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 24(%rsi), %rax
    mulq 24(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 32(%rsi), %rax
    mulq 16(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 40(%rsi), %rax
    mulq 8(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 48(%rsi), %rax
    mulq %r11
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq %rcx, 48(%rdi)
    xorq %rcx, %rcx
    movq 0(%rsi), %rax
    mulq 56(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 8(%rsi), %rax
    mulq 48(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 16(%rsi), %rax
    mulq 40(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 24(%rsi), %rax
    mulq 32(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 32(%rsi), %rax
    mulq 24(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 40(%rsi), %rax
    mulq 16(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 48(%rsi), %rax
    mulq 8(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 56(%rsi), %rax
    mulq %r11
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq %r9, 56(%rdi)
    xorq %r9, %r9
    movq 0(%rsi), %rax
    mulq 64(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 8(%rsi), %rax
    mulq 56(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 16(%rsi), %rax
    mulq 48(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 24(%rsi), %rax
    mulq 40(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 32(%rsi), %rax
    mulq 32(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 40(%rsi), %rax
    mulq 24(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 48(%rsi), %rax
    mulq 16(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 56(%rsi), %rax
    mulq 8(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 64(%rsi), %rax
    mulq %r11
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq %r10, 64(%rdi)
    xorq %r10, %r10
    movq 0(%rsi), %rax
    mulq 72(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 8(%rsi), %rax
    mulq 64(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 16(%rsi), %rax
    mulq 56(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 24(%rsi), %rax
    mulq 48(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 32(%rsi), %rax
    mulq 40(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 40(%rsi), %rax
    mulq 32(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 48(%rsi), %rax
    mulq 24(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 56(%rsi), %rax
    mulq 16(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 64(%rsi), %rax
    mulq 8(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 72(%rsi), %rax
    mulq %r11
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq %rcx, 72(%rdi)
    xorq %rcx, %rcx
    movq 0(%rsi), %rax
    mulq 80(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 8(%rsi), %rax
    mulq 72(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 16(%rsi), %rax
    mulq 64(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 24(%rsi), %rax
    mulq 56(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 32(%rsi), %rax
    mulq 48(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 40(%rsi), %rax
    mulq 40(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 48(%rsi), %rax
    mulq 32(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 56(%rsi), %rax
    mulq 24(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 64(%rsi), %rax
    mulq 16(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 72(%rsi), %rax
    mulq 8(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 80(%rsi), %rax
    mulq %r11
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq %r9, 80(%rdi)
    xorq %r9, %r9
    movq 0(%rsi), %rax
    mulq 88(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 8(%rsi), %rax
    mulq 80(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 16(%rsi), %rax
    mulq 72(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 24(%rsi), %rax
    mulq 64(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 32(%rsi), %rax
    mulq 56(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 40(%rsi), %rax
    mulq 48(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 48(%rsi), %rax
    mulq 40(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 56(%rsi), %rax
    mulq 32(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 64(%rsi), %rax
    mulq 24(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 72(%rsi), %rax
    mulq 16(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 80(%rsi), %rax
    mulq 8(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 88(%rsi), %rax
    mulq %r11
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq %r10, 88(%rdi)
    xorq %r10, %r10
    movq 0(%rsi), %rax
    mulq 96(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 8(%rsi), %rax
    mulq 88(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 16(%rsi), %rax
    mulq 80(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 24(%rsi), %rax
    mulq 72(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 32(%rsi), %rax
    mulq 64(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 40(%rsi), %rax
    mulq 56(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 48(%rsi), %rax
    mulq 48(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 56(%rsi), %rax
    mulq 40(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 64(%rsi), %rax
    mulq 32(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 72(%rsi), %rax
    mulq 24(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 80(%rsi), %rax
    mulq 16(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 88(%rsi), %rax
    mulq 8(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 96(%rsi), %rax
    mulq %r11
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq %rcx, 96(%rdi)
    xorq %rcx, %rcx
    movq 0(%rsi), %rax
    mulq 104(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 8(%rsi), %rax
    mulq 96(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 16(%rsi), %rax
    mulq 88(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 24(%rsi), %rax
    mulq 80(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 32(%rsi), %rax
    mulq 72(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 40(%rsi), %rax
    mulq 64(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 48(%rsi), %rax
    mulq 56(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 56(%rsi), %rax
    mulq 48(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 64(%rsi), %rax
    mulq 40(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 72(%rsi), %rax
    mulq 32(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 80(%rsi), %rax
    mulq 24(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 88(%rsi), %rax
    mulq 16(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 96(%rsi), %rax
    mulq 8(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 104(%rsi), %rax
    mulq %r11
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq %r9, 104(%rdi)
    xorq %r9, %r9
    movq 8(%rsi), %rax
    mulq 104(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 16(%rsi), %rax
    mulq 96(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 24(%rsi), %rax
    mulq 88(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 32(%rsi), %rax
    mulq 80(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 40(%rsi), %rax
    mulq 72(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 48(%rsi), %rax
    mulq 64(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 56(%rsi), %rax
    mulq 56(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 64(%rsi), %rax
    mulq 48(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 72(%rsi), %rax
    mulq 40(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 80(%rsi), %rax
    mulq 32(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 88(%rsi), %rax
    mulq 24(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 96(%rsi), %rax
    mulq 16(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 104(%rsi), %rax
    mulq 8(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq %r10, 112(%rdi)
    xorq %r10, %r10
    movq 16(%rsi), %rax
    mulq 104(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 24(%rsi), %rax
    mulq 96(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 32(%rsi), %rax
    mulq 88(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 40(%rsi), %rax
    mulq 80(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 48(%rsi), %rax
    mulq 72(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 56(%rsi), %rax
    mulq 64(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 64(%rsi), %rax
    mulq 56(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 72(%rsi), %rax
    mulq 48(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 80(%rsi), %rax
    mulq 40(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 88(%rsi), %rax
    mulq 32(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 96(%rsi), %rax
    mulq 24(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 104(%rsi), %rax
    mulq 16(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq %rcx, 120(%rdi)
    xorq %rcx, %rcx
    movq 24(%rsi), %rax
    mulq 104(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 32(%rsi), %rax
    mulq 96(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 40(%rsi), %rax
    mulq 88(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 48(%rsi), %rax
    mulq 80(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 56(%rsi), %rax
    mulq 72(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 64(%rsi), %rax
    mulq 64(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 72(%rsi), %rax
    mulq 56(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 80(%rsi), %rax
    mulq 48(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 88(%rsi), %rax
    mulq 40(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 96(%rsi), %rax
    mulq 32(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 104(%rsi), %rax
    mulq 24(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq %r9, 128(%rdi)
    xorq %r9, %r9
    movq 32(%rsi), %rax
    mulq 104(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 40(%rsi), %rax
    mulq 96(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 48(%rsi), %rax
    mulq 88(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 56(%rsi), %rax
    mulq 80(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 64(%rsi), %rax
    mulq 72(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 72(%rsi), %rax
    mulq 64(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 80(%rsi), %rax
    mulq 56(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 88(%rsi), %rax
    mulq 48(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 96(%rsi), %rax
    mulq 40(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 104(%rsi), %rax
    mulq 32(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq %r10, 136(%rdi)
    xorq %r10, %r10
    movq 40(%rsi), %rax
    mulq 104(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 48(%rsi), %rax
    mulq 96(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 56(%rsi), %rax
    mulq 88(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 64(%rsi), %rax
    mulq 80(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 72(%rsi), %rax
    mulq 72(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 80(%rsi), %rax
    mulq 64(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 88(%rsi), %rax
    mulq 56(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 96(%rsi), %rax
    mulq 48(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 104(%rsi), %rax
    mulq 40(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq %rcx, 144(%rdi)
    xorq %rcx, %rcx
    movq 48(%rsi), %rax
    mulq 104(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 56(%rsi), %rax
    mulq 96(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 64(%rsi), %rax
    mulq 88(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 72(%rsi), %rax
    mulq 80(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 80(%rsi), %rax
    mulq 72(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 88(%rsi), %rax
    mulq 64(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 96(%rsi), %rax
    mulq 56(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 104(%rsi), %rax
    mulq 48(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq %r9, 152(%rdi)
    xorq %r9, %r9
    movq 56(%rsi), %rax
    mulq 104(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 64(%rsi), %rax
    mulq 96(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 72(%rsi), %rax
    mulq 88(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 80(%rsi), %rax
    mulq 80(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 88(%rsi), %rax
    mulq 72(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 96(%rsi), %rax
    mulq 64(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 104(%rsi), %rax
    mulq 56(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq %r10, 160(%rdi)
    xorq %r10, %r10
    movq 64(%rsi), %rax
    mulq 104(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 72(%rsi), %rax
    mulq 96(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 80(%rsi), %rax
    mulq 88(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 88(%rsi), %rax
    mulq 80(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 96(%rsi), %rax
    mulq 72(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 104(%rsi), %rax
    mulq 64(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq %rcx, 168(%rdi)
    xorq %rcx, %rcx
    movq 72(%rsi), %rax
    mulq 104(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 80(%rsi), %rax
    mulq 96(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 88(%rsi), %rax
    mulq 88(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 96(%rsi), %rax
    mulq 80(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 104(%rsi), %rax
    mulq 72(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq %r9, 176(%rdi)
    xorq %r9, %r9
    movq 80(%rsi), %rax
    mulq 104(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 88(%rsi), %rax
    mulq 96(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 96(%rsi), %rax
    mulq 88(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 104(%rsi), %rax
    mulq 80(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq %r10, 184(%rdi)
    xorq %r10, %r10
    movq 88(%rsi), %rax
    mulq 104(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 96(%rsi), %rax
    mulq 96(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 104(%rsi), %rax
    mulq 88(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq %rcx, 192(%rdi)
    xorq %rcx, %rcx
    movq 96(%rsi), %rax
    mulq 104(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 104(%rsi), %rax
    mulq 96(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq %r9, 200(%rdi)
    xorq %r9, %r9
    movq 104(%rsi), %rax
    mulq 104(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq %r10, 208(%rdi)
    movq %rcx, 216(%rdi)
    movq %rcx, %rax
    ret
    .cfi_endproc
.size .Lmul_fixed_14_14, .-.Lmul_fixed_14_14
.p2align 6
.type .Lmul_fixed_15_15, @function
.Lmul_fixed_15_15:
    .cfi_startproc
    endbr64
    movq %rcx, %r8
    movq (%r8), %r11
    xorl %ecx, %ecx
    xorl %r10d, %r10d
    movq 0(%rsi), %rax
    mulq %r11
    movq %rax, 0(%rdi)
    movq %rdx, %r9
    movq 0(%rsi), %rax
    mulq 8(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 8(%rsi), %rax
    mulq %r11
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq %r9, 8(%rdi)
    xorq %r9, %r9
    movq 0(%rsi), %rax
    mulq 16(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 8(%rsi), %rax
    mulq 8(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 16(%rsi), %rax
    mulq %r11
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq %r10, 16(%rdi)
    xorq %r10, %r10
    movq 0(%rsi), %rax
    mulq 24(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 8(%rsi), %rax
    mulq 16(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 16(%rsi), %rax
    mulq 8(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 24(%rsi), %rax
    mulq %r11
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq %rcx, 24(%rdi)
    xorq %rcx, %rcx
    movq 0(%rsi), %rax
    mulq 32(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 8(%rsi), %rax
    mulq 24(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 16(%rsi), %rax
    mulq 16(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 24(%rsi), %rax
    mulq 8(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 32(%rsi), %rax
    mulq %r11
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq %r9, 32(%rdi)
    xorq %r9, %r9
    movq 0(%rsi), %rax
    mulq 40(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 8(%rsi), %rax
    mulq 32(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 16(%rsi), %rax
    mulq 24(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 24(%rsi), %rax
    mulq 16(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 32(%rsi), %rax
    mulq 8(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 40(%rsi), %rax
    mulq %r11
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq %r10, 40(%rdi)
    xorq %r10, %r10
    movq 0(%rsi), %rax
    mulq 48(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 8(%rsi), %rax
    mulq 40(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 16(%rsi), %rax
    mulq 32(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 24(%rsi), %rax
    mulq 24(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 32(%rsi), %rax
    mulq 16(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 40(%rsi), %rax
    mulq 8(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 48(%rsi), %rax
    mulq %r11
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq %rcx, 48(%rdi)
    xorq %rcx, %rcx
    movq 0(%rsi), %rax
    mulq 56(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 8(%rsi), %rax
    mulq 48(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 16(%rsi), %rax
    mulq 40(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 24(%rsi), %rax
    mulq 32(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 32(%rsi), %rax
    mulq 24(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 40(%rsi), %rax
    mulq 16(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 48(%rsi), %rax
    mulq 8(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 56(%rsi), %rax
    mulq %r11
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq %r9, 56(%rdi)
    xorq %r9, %r9
    movq 0(%rsi), %rax
    mulq 64(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 8(%rsi), %rax
    mulq 56(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 16(%rsi), %rax
    mulq 48(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 24(%rsi), %rax
    mulq 40(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 32(%rsi), %rax
    mulq 32(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 40(%rsi), %rax
    mulq 24(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 48(%rsi), %rax
    mulq 16(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 56(%rsi), %rax
    mulq 8(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 64(%rsi), %rax
    mulq %r11
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq %r10, 64(%rdi)
    xorq %r10, %r10
    movq 0(%rsi), %rax
    mulq 72(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 8(%rsi), %rax
    mulq 64(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 16(%rsi), %rax
    mulq 56(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 24(%rsi), %rax
    mulq 48(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 32(%rsi), %rax
    mulq 40(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 40(%rsi), %rax
    mulq 32(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 48(%rsi), %rax
    mulq 24(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 56(%rsi), %rax
    mulq 16(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 64(%rsi), %rax
    mulq 8(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 72(%rsi), %rax
    mulq %r11
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq %rcx, 72(%rdi)
    xorq %rcx, %rcx
    movq 0(%rsi), %rax
    mulq 80(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 8(%rsi), %rax
    mulq 72(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 16(%rsi), %rax
    mulq 64(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 24(%rsi), %rax
    mulq 56(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 32(%rsi), %rax
    mulq 48(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 40(%rsi), %rax
    mulq 40(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 48(%rsi), %rax
    mulq 32(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 56(%rsi), %rax
    mulq 24(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 64(%rsi), %rax
    mulq 16(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 72(%rsi), %rax
    mulq 8(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 80(%rsi), %rax
    mulq %r11
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq %r9, 80(%rdi)
    xorq %r9, %r9
    movq 0(%rsi), %rax
    mulq 88(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 8(%rsi), %rax
    mulq 80(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 16(%rsi), %rax
    mulq 72(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 24(%rsi), %rax
    mulq 64(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 32(%rsi), %rax
    mulq 56(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 40(%rsi), %rax
    mulq 48(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 48(%rsi), %rax
    mulq 40(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 56(%rsi), %rax
    mulq 32(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 64(%rsi), %rax
    mulq 24(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 72(%rsi), %rax
    mulq 16(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 80(%rsi), %rax
    mulq 8(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 88(%rsi), %rax
    mulq %r11
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq %r10, 88(%rdi)
    xorq %r10, %r10
    movq 0(%rsi), %rax
    mulq 96(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 8(%rsi), %rax
    mulq 88(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 16(%rsi), %rax
    mulq 80(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 24(%rsi), %rax
    mulq 72(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 32(%rsi), %rax
    mulq 64(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 40(%rsi), %rax
    mulq 56(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 48(%rsi), %rax
    mulq 48(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 56(%rsi), %rax
    mulq 40(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 64(%rsi), %rax
    mulq 32(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 72(%rsi), %rax
    mulq 24(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 80(%rsi), %rax
    mulq 16(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 88(%rsi), %rax
    mulq 8(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 96(%rsi), %rax
    mulq %r11
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq %rcx, 96(%rdi)
    xorq %rcx, %rcx
    movq 0(%rsi), %rax
    mulq 104(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 8(%rsi), %rax
    mulq 96(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 16(%rsi), %rax
    mulq 88(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 24(%rsi), %rax
    mulq 80(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 32(%rsi), %rax
    mulq 72(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 40(%rsi), %rax
    mulq 64(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 48(%rsi), %rax
    mulq 56(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 56(%rsi), %rax
    mulq 48(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 64(%rsi), %rax
    mulq 40(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 72(%rsi), %rax
    mulq 32(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 80(%rsi), %rax
    mulq 24(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 88(%rsi), %rax
    mulq 16(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 96(%rsi), %rax
    mulq 8(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 104(%rsi), %rax
    mulq %r11
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq %r9, 104(%rdi)
    xorq %r9, %r9
    movq 0(%rsi), %rax
    mulq 112(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 8(%rsi), %rax
    mulq 104(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 16(%rsi), %rax
    mulq 96(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 24(%rsi), %rax
    mulq 88(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 32(%rsi), %rax
    mulq 80(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 40(%rsi), %rax
    mulq 72(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 48(%rsi), %rax
    mulq 64(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 56(%rsi), %rax
    mulq 56(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 64(%rsi), %rax
    mulq 48(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 72(%rsi), %rax
    mulq 40(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 80(%rsi), %rax
    mulq 32(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 88(%rsi), %rax
    mulq 24(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 96(%rsi), %rax
    mulq 16(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 104(%rsi), %rax
    mulq 8(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 112(%rsi), %rax
    mulq %r11
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq %r10, 112(%rdi)
    xorq %r10, %r10
    movq 8(%rsi), %rax
    mulq 112(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 16(%rsi), %rax
    mulq 104(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 24(%rsi), %rax
    mulq 96(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 32(%rsi), %rax
    mulq 88(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 40(%rsi), %rax
    mulq 80(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 48(%rsi), %rax
    mulq 72(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 56(%rsi), %rax
    mulq 64(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 64(%rsi), %rax
    mulq 56(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 72(%rsi), %rax
    mulq 48(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 80(%rsi), %rax
    mulq 40(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 88(%rsi), %rax
    mulq 32(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 96(%rsi), %rax
    mulq 24(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 104(%rsi), %rax
    mulq 16(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 112(%rsi), %rax
    mulq 8(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq %rcx, 120(%rdi)
    xorq %rcx, %rcx
    movq 16(%rsi), %rax
    mulq 112(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 24(%rsi), %rax
    mulq 104(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 32(%rsi), %rax
    mulq 96(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 40(%rsi), %rax
    mulq 88(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 48(%rsi), %rax
    mulq 80(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 56(%rsi), %rax
    mulq 72(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 64(%rsi), %rax
    mulq 64(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 72(%rsi), %rax
    mulq 56(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 80(%rsi), %rax
    mulq 48(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 88(%rsi), %rax
    mulq 40(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 96(%rsi), %rax
    mulq 32(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 104(%rsi), %rax
    mulq 24(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 112(%rsi), %rax
    mulq 16(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq %r9, 128(%rdi)
    xorq %r9, %r9
    movq 24(%rsi), %rax
    mulq 112(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 32(%rsi), %rax
    mulq 104(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 40(%rsi), %rax
    mulq 96(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 48(%rsi), %rax
    mulq 88(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 56(%rsi), %rax
    mulq 80(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 64(%rsi), %rax
    mulq 72(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 72(%rsi), %rax
    mulq 64(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 80(%rsi), %rax
    mulq 56(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 88(%rsi), %rax
    mulq 48(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 96(%rsi), %rax
    mulq 40(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 104(%rsi), %rax
    mulq 32(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 112(%rsi), %rax
    mulq 24(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq %r10, 136(%rdi)
    xorq %r10, %r10
    movq 32(%rsi), %rax
    mulq 112(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 40(%rsi), %rax
    mulq 104(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 48(%rsi), %rax
    mulq 96(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 56(%rsi), %rax
    mulq 88(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 64(%rsi), %rax
    mulq 80(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 72(%rsi), %rax
    mulq 72(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 80(%rsi), %rax
    mulq 64(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 88(%rsi), %rax
    mulq 56(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 96(%rsi), %rax
    mulq 48(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 104(%rsi), %rax
    mulq 40(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 112(%rsi), %rax
    mulq 32(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq %rcx, 144(%rdi)
    xorq %rcx, %rcx
    movq 40(%rsi), %rax
    mulq 112(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 48(%rsi), %rax
    mulq 104(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 56(%rsi), %rax
    mulq 96(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 64(%rsi), %rax
    mulq 88(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 72(%rsi), %rax
    mulq 80(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 80(%rsi), %rax
    mulq 72(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 88(%rsi), %rax
    mulq 64(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 96(%rsi), %rax
    mulq 56(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 104(%rsi), %rax
    mulq 48(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 112(%rsi), %rax
    mulq 40(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq %r9, 152(%rdi)
    xorq %r9, %r9
    movq 48(%rsi), %rax
    mulq 112(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 56(%rsi), %rax
    mulq 104(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 64(%rsi), %rax
    mulq 96(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 72(%rsi), %rax
    mulq 88(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 80(%rsi), %rax
    mulq 80(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 88(%rsi), %rax
    mulq 72(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 96(%rsi), %rax
    mulq 64(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 104(%rsi), %rax
    mulq 56(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 112(%rsi), %rax
    mulq 48(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq %r10, 160(%rdi)
    xorq %r10, %r10
    movq 56(%rsi), %rax
    mulq 112(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 64(%rsi), %rax
    mulq 104(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 72(%rsi), %rax
    mulq 96(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 80(%rsi), %rax
    mulq 88(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 88(%rsi), %rax
    mulq 80(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 96(%rsi), %rax
    mulq 72(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 104(%rsi), %rax
    mulq 64(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 112(%rsi), %rax
    mulq 56(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq %rcx, 168(%rdi)
    xorq %rcx, %rcx
    movq 64(%rsi), %rax
    mulq 112(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 72(%rsi), %rax
    mulq 104(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 80(%rsi), %rax
    mulq 96(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 88(%rsi), %rax
    mulq 88(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 96(%rsi), %rax
    mulq 80(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 104(%rsi), %rax
    mulq 72(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 112(%rsi), %rax
    mulq 64(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq %r9, 176(%rdi)
    xorq %r9, %r9
    movq 72(%rsi), %rax
    mulq 112(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 80(%rsi), %rax
    mulq 104(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 88(%rsi), %rax
    mulq 96(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 96(%rsi), %rax
    mulq 88(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 104(%rsi), %rax
    mulq 80(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 112(%rsi), %rax
    mulq 72(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq %r10, 184(%rdi)
    xorq %r10, %r10
    movq 80(%rsi), %rax
    mulq 112(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 88(%rsi), %rax
    mulq 104(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 96(%rsi), %rax
    mulq 96(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 104(%rsi), %rax
    mulq 88(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 112(%rsi), %rax
    mulq 80(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq %rcx, 192(%rdi)
    xorq %rcx, %rcx
    movq 88(%rsi), %rax
    mulq 112(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 96(%rsi), %rax
    mulq 104(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 104(%rsi), %rax
    mulq 96(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq 112(%rsi), %rax
    mulq 88(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq %r9, 200(%rdi)
    xorq %r9, %r9
    movq 96(%rsi), %rax
    mulq 112(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 104(%rsi), %rax
    mulq 104(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq 112(%rsi), %rax
    mulq 96(%r8)
    addq %rax, %r10
    adcq %rdx, %rcx
    adcq $0, %r9
    movq %r10, 208(%rdi)
    xorq %r10, %r10
    movq 104(%rsi), %rax
    mulq 112(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq 112(%rsi), %rax
    mulq 104(%r8)
    addq %rax, %rcx
    adcq %rdx, %r9
    adcq $0, %r10
    movq %rcx, 216(%rdi)
    xorq %rcx, %rcx
    movq 112(%rsi), %rax
    mulq 112(%r8)
    addq %rax, %r9
    adcq %rdx, %r10
    adcq $0, %rcx
    movq %r9, 224(%rdi)
    movq %r10, 232(%rdi)
    movq %r10, %rax
    ret
    .cfi_endproc
.size .Lmul_fixed_15_15, .-.Lmul_fixed_15_15
.section .note.GNU-stack,"",@progbits
