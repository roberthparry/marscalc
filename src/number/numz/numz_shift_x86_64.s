/**
 * @file numz_shift_x86_64.s
 * @brief Native word shifts and selected alignment/addition kernels with bounded exact carries.
 *
 * Paired words share two packed shift counts. Overlapping source loads supply
 * the adjacent word's contribution without crossing the supplied span. Left
 * shifts descend and right shifts ascend to preserve unread aliased input,
 * including overlapping outputs moved in the corresponding direction.
 * All entry, loop, tail and carry handling is native SysV code; no storage is
 * allocated or retained and only caller-saved registers are used. The shared
 * shifted-add entry combines paired alignment with a continuous ADC chain.
 * A loader-selected BMI2 alternative joins scalar shifted contributions without disturbing CF;
 * processors without BMI2 retain the baseline SSE2 alignment/addition entry.
 * Shifted subtraction chooses its operand direction once and retains one continuous SBB chain.
 * Four- and eight-word paths retain packed shifts through their final pair,
 * using byte-lane shifts to supply the missing neighbour without a scalar tail.
 * A second right-shift entry shares the same complete body and omits computing
 * the displaced bits for consumers that explicitly discard them.
 * Separately admitted AVX2 entries process eight words per loop for wide controlled and owning spans,
 * retaining bounded reads, displaced left bits, directional aliases and baseline short-span tails.
 */
.text
.p2align 4
.globl numz_shift_left_words
.type numz_shift_left_words, @function
numz_shift_left_words:
    .cfi_startproc
    endbr64
    xorl %eax, %eax
    testq %rdx, %rdx
    jz .Lshift_left_done
    negl %ecx
    movq -8(%rsi,%rdx,8), %rax
    shrq %cl, %rax
    negl %ecx
.Lshift_left_prepared:
    subq $2, %rdx
    js .Lshift_left_low
    jz .Lshift_left_two
    movd %ecx, %xmm4
    movl $64, %r8d
    subl %ecx, %r8d
    movd %r8d, %xmm5
    cmpq $2, %rdx
    je .Lshift_left_four
    cmpq $6, %rdx
    je .Lshift_left_eight
.p2align 4
.Lshift_left_pair:
    movdqu (%rsi,%rdx,8), %xmm0
    movdqu -8(%rsi,%rdx,8), %xmm1
    psllq %xmm4, %xmm0
    psrlq %xmm5, %xmm1
    por %xmm1, %xmm0
    movups %xmm0, (%rdi,%rdx,8)
    subq $2, %rdx
    jg .Lshift_left_pair
    js .Lshift_left_low
.Lshift_left_two:
    movq 8(%rsi), %r8
    movq (%rsi), %r9
    shldq %cl, %r9, %r8
    movq %r8, 8(%rdi)
.Lshift_left_low:
    movq (%rsi), %r8
    shlq %cl, %r8
    movq %r8, (%rdi)
.Lshift_left_done:
    ret
.Lshift_left_eight:
    movdqu 48(%rsi), %xmm0
    movdqu 40(%rsi), %xmm1
    psllq %xmm4, %xmm0
    psrlq %xmm5, %xmm1
    por %xmm1, %xmm0
    movups %xmm0, 48(%rdi)
    movdqu 32(%rsi), %xmm0
    movdqu 24(%rsi), %xmm1
    psllq %xmm4, %xmm0
    psrlq %xmm5, %xmm1
    por %xmm1, %xmm0
    movups %xmm0, 32(%rdi)
.Lshift_left_four:
    movdqu 16(%rsi), %xmm0
    movdqu 8(%rsi), %xmm1
    psllq %xmm4, %xmm0
    psrlq %xmm5, %xmm1
    por %xmm1, %xmm0
    movups %xmm0, 16(%rdi)
    movdqu (%rsi), %xmm0
    movdqa %xmm0, %xmm1
    pslldq $8, %xmm1
    psllq %xmm4, %xmm0
    psrlq %xmm5, %xmm1
    por %xmm1, %xmm0
    movups %xmm0, (%rdi)
    ret
    .cfi_endproc
.size numz_shift_left_words, .-numz_shift_left_words

.p2align 4
.globl numz_shift_left_words_avx2
.hidden numz_shift_left_words_avx2
.type numz_shift_left_words_avx2, @function
numz_shift_left_words_avx2:
    .cfi_startproc
    endbr64
    cmpq $12, %rdx
    jb numz_shift_left_words
    negl %ecx
    movq -8(%rsi,%rdx,8), %rax
    shrq %cl, %rax
    negl %ecx
    vmovd %ecx, %xmm4
    movl $64, %r8d
    subl %ecx, %r8d
    vmovd %r8d, %xmm5
.p2align 4
.Lshift_left_avx2_eight:
    vmovdqu -32(%rsi,%rdx,8), %ymm0
    vmovdqu -40(%rsi,%rdx,8), %ymm1
    vmovdqu -64(%rsi,%rdx,8), %ymm2
    vmovdqu -72(%rsi,%rdx,8), %ymm3
    vpsllq %xmm4, %ymm0, %ymm0
    vpsrlq %xmm5, %ymm1, %ymm1
    vpsllq %xmm4, %ymm2, %ymm2
    vpsrlq %xmm5, %ymm3, %ymm3
    vpor %ymm1, %ymm0, %ymm0
    vpor %ymm3, %ymm2, %ymm2
    vmovdqu %ymm0, -32(%rdi,%rdx,8)
    vmovdqu %ymm2, -64(%rdi,%rdx,8)
    subq $8, %rdx
    cmpq $9, %rdx
    jae .Lshift_left_avx2_eight
    cmpq $5, %rdx
    jb .Lshift_left_avx2_tail
    vmovdqu -32(%rsi,%rdx,8), %ymm0
    vmovdqu -40(%rsi,%rdx,8), %ymm1
    vpsllq %xmm4, %ymm0, %ymm0
    vpsrlq %xmm5, %ymm1, %ymm1
    vpor %ymm1, %ymm0, %ymm0
    vmovdqu %ymm0, -32(%rdi,%rdx,8)
    subq $4, %rdx
.Lshift_left_avx2_tail:
    vzeroupper
    jmp .Lshift_left_prepared
    .cfi_endproc
.size numz_shift_left_words_avx2, .-numz_shift_left_words_avx2

.p2align 4
.globl numz_shift_right_words
.type numz_shift_right_words, @function
numz_shift_right_words:
    .cfi_startproc
    endbr64
    xorl %eax, %eax
    testq %rdx, %rdx
    jz .Lshift_right_done
    negl %ecx
    movq (%rsi), %rax
    shlq %cl, %rax
    negl %ecx
.Lshift_right_body:
    cmpq $3, %rdx
    jb .Lshift_right_tail
    movd %ecx, %xmm4
    movl $64, %r8d
    subl %ecx, %r8d
    movd %r8d, %xmm5
    cmpq $4, %rdx
    je .Lshift_right_four
    cmpq $8, %rdx
    je .Lshift_right_eight
.p2align 4
.Lshift_right_pair:
    movdqu (%rsi), %xmm0
    movdqu 8(%rsi), %xmm1
    psrlq %xmm4, %xmm0
    psllq %xmm5, %xmm1
    por %xmm1, %xmm0
    movups %xmm0, (%rdi)
    leaq 16(%rsi), %rsi
    leaq 16(%rdi), %rdi
    subq $2, %rdx
    cmpq $3, %rdx
    jae .Lshift_right_pair
.Lshift_right_tail:
    cmpq $2, %rdx
    jb .Lshift_right_high
    movq (%rsi), %r8
    movq 8(%rsi), %r9
    shrdq %cl, %r9, %r8
    movq %r8, (%rdi)
    leaq 8(%rsi), %rsi
    leaq 8(%rdi), %rdi
.Lshift_right_high:
    movq (%rsi), %r8
    shrq %cl, %r8
    movq %r8, (%rdi)
.Lshift_right_done:
    ret
.Lshift_right_eight:
    movdqu (%rsi), %xmm0
    movdqu 8(%rsi), %xmm1
    psrlq %xmm4, %xmm0
    psllq %xmm5, %xmm1
    por %xmm1, %xmm0
    movups %xmm0, (%rdi)
    movdqu 16(%rsi), %xmm0
    movdqu 24(%rsi), %xmm1
    psrlq %xmm4, %xmm0
    psllq %xmm5, %xmm1
    por %xmm1, %xmm0
    movups %xmm0, 16(%rdi)
    leaq 32(%rsi), %rsi
    leaq 32(%rdi), %rdi
.Lshift_right_four:
    movdqu (%rsi), %xmm0
    movdqu 8(%rsi), %xmm1
    psrlq %xmm4, %xmm0
    psllq %xmm5, %xmm1
    por %xmm1, %xmm0
    movups %xmm0, (%rdi)
    movdqu 16(%rsi), %xmm0
    movdqa %xmm0, %xmm1
    psrldq $8, %xmm1
    psrlq %xmm4, %xmm0
    psllq %xmm5, %xmm1
    por %xmm1, %xmm0
    movups %xmm0, 16(%rdi)
    ret
.p2align 4
.globl numz_shift_right_words_discard
.hidden numz_shift_right_words_discard
.type numz_shift_right_words_discard, @function
numz_shift_right_words_discard:
    endbr64
    testq %rdx, %rdx
    jz .Lshift_right_done
    jmp .Lshift_right_body
    .cfi_endproc
.size numz_shift_right_words_discard, .-numz_shift_right_words_discard
.size numz_shift_right_words, .-numz_shift_right_words

.p2align 4
.hidden numz_add_shifted_words_x86_64
.globl numz_add_shifted_words_x86_64
.type numz_add_shifted_words_x86_64, @function
numz_add_shifted_words_x86_64:
    .cfi_startproc
    endbr64
    xorl %eax, %eax
    testq %rcx, %rcx
    jz .Lshift_add_done
    movq %rcx, %r11
    movd %r8d, %xmm4
    movl $64, %eax
    subl %r8d, %eax
    movd %eax, %xmm5
    movq -8(%rsi,%rcx,8), %r9
    movl %eax, %ecx
    shrq %cl, %r9
    movq %r11, %r10
    shrq $1, %r10
    jz .Lshift_add_single
    movdqu (%rsi), %xmm0
    movdqa %xmm0, %xmm1
    pslldq $8, %xmm1
    psllq %xmm4, %xmm0
    psrlq %xmm5, %xmm1
    por %xmm1, %xmm0
    clc
.Lshift_add_pair:
    movq %xmm0, %rax
    adcq (%rdx), %rax
    movq %rax, (%rdi)
    psrldq $8, %xmm0
    movq %xmm0, %rax
    adcq 8(%rdx), %rax
    movq %rax, 8(%rdi)
    leaq 16(%rsi), %rsi
    leaq 16(%rdx), %rdx
    leaq 16(%rdi), %rdi
    decq %r10
    jz .Lshift_add_tail
    movdqu (%rsi), %xmm0
    movdqu -8(%rsi), %xmm1
    psllq %xmm4, %xmm0
    psrlq %xmm5, %xmm1
    por %xmm1, %xmm0
    jmp .Lshift_add_pair
.Lshift_add_tail:
    setc %al
    testb $1, %r11b
    jnz .Lshift_add_odd
    btl $0, %eax
    adcq $0, %r9
    movq %r9, %rax
    ret
.Lshift_add_odd:
    movzbl %al, %r10d
    movq (%rsi), %rax
    movq -8(%rsi), %r11
    movl %r8d, %ecx
    shldq %cl, %r11, %rax
    btl $0, %r10d
    adcq (%rdx), %rax
    movq %rax, (%rdi)
    adcq $0, %r9
    movq %r9, %rax
    ret
.Lshift_add_single:
    movq (%rsi), %rax
    movl %r8d, %ecx
    shlq %cl, %rax
    addq (%rdx), %rax
    movq %rax, (%rdi)
    adcq $0, %r9
    movq %r9, %rax
.Lshift_add_done:
    ret
    .cfi_endproc
.size numz_add_shifted_words_x86_64, .-numz_add_shifted_words_x86_64

/* SHLX/SHRX leave CF intact. Their non-overlapping contributions join with LEA, preserving one
 * uninterrupted ADC chain. Two words share pointer updates and a loop branch; no SIMD transfers,
 * saved registers, calls, scratch spans or floating controls are needed. */
.p2align 4
.hidden numz_add_shifted_words_bmi2
.globl numz_add_shifted_words_bmi2
.type numz_add_shifted_words_bmi2, @function
numz_add_shifted_words_bmi2:
    .cfi_startproc
    endbr64
    xorl %eax, %eax
    testq %rcx, %rcx
    jz .Lshift_add_bmi2_return
    movl $64, %r9d
    subl %r8d, %r9d
    xorl %r11d, %r11d
    movq %rcx, %rax
    shrq $1, %rcx
    testb $1, %al
    jnz .Lshift_add_bmi2_first
    clc
    jmp .Lshift_add_bmi2_pair
.Lshift_add_bmi2_first:
    movq (%rsi), %rax
    shlxq %r8, %rax, %r10
    shrxq %r9, %rax, %r11
    addq (%rdx), %r10
    movq %r10, (%rdi)
    leaq 8(%rsi), %rsi
    leaq 8(%rdx), %rdx
    leaq 8(%rdi), %rdi
    jrcxz .Lshift_add_bmi2_finish
.Lshift_add_bmi2_pair:
    movq (%rsi), %rax
    shlxq %r8, %rax, %r10
    leaq (%r10,%r11), %r10
    shrxq %r9, %rax, %r11
    adcq (%rdx), %r10
    movq %r10, (%rdi)
    movq 8(%rsi), %rax
    shlxq %r8, %rax, %r10
    leaq (%r10,%r11), %r10
    shrxq %r9, %rax, %r11
    adcq 8(%rdx), %r10
    movq %r10, 8(%rdi)
    leaq 16(%rsi), %rsi
    leaq 16(%rdx), %rdx
    leaq 16(%rdi), %rdi
    decq %rcx
    jnz .Lshift_add_bmi2_pair
.Lshift_add_bmi2_finish:
    movq %r11, %rax
    adcq $0, %rax
.Lshift_add_bmi2_return:
    ret
    .cfi_endproc
.size numz_add_shifted_words_bmi2, .-numz_add_shifted_words_bmi2
/* The direction is selected once; both complete native loops preserve the same SBB chain. */
.p2align 4
.hidden num_integer_subtract_shifted_words
.globl num_integer_subtract_shifted_words
.type num_integer_subtract_shifted_words, @function
num_integer_subtract_shifted_words:
    .cfi_startproc
    endbr64
    testb %r9b, %r9b
    jnz .Lshift_sub_reverse_entry
    xorl %eax, %eax
    testq %rcx, %rcx
    jz .Lshift_sub_done
    movq %rcx, %r11
    movd %r8d, %xmm4
    movl $64, %eax
    subl %r8d, %eax
    movd %eax, %xmm5
    movq -8(%rsi,%rcx,8), %r9
    movl %eax, %ecx
    shrq %cl, %r9
    movq %r11, %r10
    shrq $1, %r10
    jz .Lshift_sub_single
    movdqu (%rsi), %xmm0
    movdqa %xmm0, %xmm1
    pslldq $8, %xmm1
    psllq %xmm4, %xmm0
    psrlq %xmm5, %xmm1
    por %xmm1, %xmm0
    clc
.Lshift_sub_pair:
    movq %xmm0, %rax
    sbbq (%rdx), %rax
    movq %rax, (%rdi)
    psrldq $8, %xmm0
    movq %xmm0, %rax
    sbbq 8(%rdx), %rax
    movq %rax, 8(%rdi)
    leaq 16(%rsi), %rsi
    leaq 16(%rdx), %rdx
    leaq 16(%rdi), %rdi
    decq %r10
    jz .Lshift_sub_tail
    movdqu (%rsi), %xmm0
    movdqu -8(%rsi), %xmm1
    psllq %xmm4, %xmm0
    psrlq %xmm5, %xmm1
    por %xmm1, %xmm0
    jmp .Lshift_sub_pair
.Lshift_sub_tail:
    setc %al
    testb $1, %r11b
    jnz .Lshift_sub_odd
    btl $0, %eax
    sbbq $0, %r9
    movq %r9, %rax
    ret
.Lshift_sub_odd:
    movzbl %al, %r10d
    movq (%rsi), %rax
    movq -8(%rsi), %r11
    movl %r8d, %ecx
    shldq %cl, %r11, %rax
    btl $0, %r10d
    sbbq (%rdx), %rax
    movq %rax, (%rdi)
    sbbq $0, %r9
    movq %r9, %rax
    ret
.Lshift_sub_single:
    movq (%rsi), %rax
    movl %r8d, %ecx
    shlq %cl, %rax
    subq (%rdx), %rax
    movq %rax, (%rdi)
    sbbq $0, %r9
    movq %r9, %rax
.Lshift_sub_done:
    ret
.Lshift_sub_reverse_entry:
    xorl %eax, %eax
    testq %rcx, %rcx
    jz .Lshift_sub_reverse_done
    movq %rcx, %r11
    movd %r8d, %xmm4
    movl $64, %eax
    subl %r8d, %eax
    movd %eax, %xmm5
    movq -8(%rsi,%rcx,8), %r9
    movl %eax, %ecx
    shrq %cl, %r9
    negq %r9
    movq %r11, %r10
    shrq $1, %r10
    jz .Lshift_sub_reverse_single
    movdqu (%rsi), %xmm0
    movdqa %xmm0, %xmm1
    pslldq $8, %xmm1
    psllq %xmm4, %xmm0
    psrlq %xmm5, %xmm1
    por %xmm1, %xmm0
    clc
.Lshift_sub_reverse_pair:
    movq %xmm0, %rcx
    movq (%rdx), %rax
    sbbq %rcx, %rax
    movq %rax, (%rdi)
    psrldq $8, %xmm0
    movq %xmm0, %rcx
    movq 8(%rdx), %rax
    sbbq %rcx, %rax
    movq %rax, 8(%rdi)
    leaq 16(%rsi), %rsi
    leaq 16(%rdx), %rdx
    leaq 16(%rdi), %rdi
    decq %r10
    jz .Lshift_sub_reverse_tail
    movdqu (%rsi), %xmm0
    movdqu -8(%rsi), %xmm1
    psllq %xmm4, %xmm0
    psrlq %xmm5, %xmm1
    por %xmm1, %xmm0
    jmp .Lshift_sub_reverse_pair
.Lshift_sub_reverse_tail:
    setc %al
    testb $1, %r11b
    jnz .Lshift_sub_reverse_odd
    btl $0, %eax
    sbbq $0, %r9
    movq %r9, %rax
    ret
.Lshift_sub_reverse_odd:
    movzbl %al, %r10d
    movq (%rsi), %rax
    movq -8(%rsi), %r11
    movl %r8d, %ecx
    shldq %cl, %r11, %rax
    btl $0, %r10d
    movq %rax, %rcx
    movq (%rdx), %rax
    sbbq %rcx, %rax
    movq %rax, (%rdi)
    sbbq $0, %r9
    movq %r9, %rax
    ret
.Lshift_sub_reverse_single:
    movq (%rsi), %rax
    movl %r8d, %ecx
    shlq %cl, %rax
    movq %rax, %rcx
    movq (%rdx), %rax
    subq %rcx, %rax
    movq %rax, (%rdi)
    sbbq $0, %r9
    movq %r9, %rax
.Lshift_sub_reverse_done:
    ret
    .cfi_endproc
.size num_integer_subtract_shifted_words, .-num_integer_subtract_shifted_words
/* Appending this separately selected entry preserves the placement of existing integer kernels. */
.text
.p2align 4
.hidden numz_shift_right_words_discard_avx2
.globl numz_shift_right_words_discard_avx2
.type numz_shift_right_words_discard_avx2, @function
numz_shift_right_words_discard_avx2:
    .cfi_startproc
    endbr64
    cmpq $12, %rdx
    jb numz_shift_right_words_discard
    vmovd %ecx, %xmm4
    movl $64, %r8d
    subl %ecx, %r8d
    vmovd %r8d, %xmm5
.p2align 4
.Lshift_right_avx2_eight:
    vmovdqu (%rsi), %ymm0
    vmovdqu 8(%rsi), %ymm1
    vmovdqu 32(%rsi), %ymm2
    vmovdqu 40(%rsi), %ymm3
    vpsrlq %xmm4, %ymm0, %ymm0
    vpsllq %xmm5, %ymm1, %ymm1
    vpsrlq %xmm4, %ymm2, %ymm2
    vpsllq %xmm5, %ymm3, %ymm3
    vpor %ymm1, %ymm0, %ymm0
    vpor %ymm3, %ymm2, %ymm2
    vmovdqu %ymm0, (%rdi)
    vmovdqu %ymm2, 32(%rdi)
    addq $64, %rsi
    addq $64, %rdi
    subq $8, %rdx
    cmpq $9, %rdx
    jae .Lshift_right_avx2_eight
    cmpq $5, %rdx
    jb .Lshift_right_avx2_tail
    vmovdqu (%rsi), %ymm0
    vmovdqu 8(%rsi), %ymm1
    vpsrlq %xmm4, %ymm0, %ymm0
    vpsllq %xmm5, %ymm1, %ymm1
    vpor %ymm1, %ymm0, %ymm0
    vmovdqu %ymm0, (%rdi)
    addq $32, %rsi
    addq $32, %rdi
    subq $4, %rdx
.Lshift_right_avx2_tail:
    vzeroupper
    jmp .Lshift_right_body
    .cfi_endproc
.size numz_shift_right_words_discard_avx2, .-numz_shift_right_words_discard_avx2

.section .note.GNU-stack,"",@progbits
