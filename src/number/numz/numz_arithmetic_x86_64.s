/**
 * @file numz_arithmetic_x86_64.s
 * @brief Independent baseline combination after the owner has selected bounded integer inputs.
 *
 * At least one input has two words; the other has at most two. Effective signs
 * select addition or magnitude subtraction. Only significant input words are
 * loaded: zero may supply no readable digits. Only overflow writes a third digit, after checking
 * its capacity. All source values precede aliased writes; no optional ISA occurs.
 * Ordered unequal magnitudes share a second entry. Three through five-word
 * magnitudes combined with up to three words use bounded flag-preserving carry chains;
 * other lengths retain existing word kernels and the owner's growth fallback.
 * Short products combine capacity checks, sign selection and one-/two-word
 * multiplication in one entry; growth retains the owner's transactional policy.
 * Reusable multiplication dispatch reaches one-/two-word multipliers before
 * the general shape selector, sharing the existing alias-safe word kernels.
 * Four-word by one-word reusable products combine paired native multiplications
 * and final metadata publication in one frame-free entry after proving capacity.
 * Owning sums/differences allocate their final span once and share the existing
 * magnitude kernels. Bounded heap and primitive combinations share register
 * arithmetic and the existing magnitude constructor; scoped and unsupported
 * mixed inputs retain the portable ownership policy.
 * Owning products write directly into final adjacent storage for bounded heap
 * magnitudes. Full-width native, mixed and heap pairs share one register-based
 * constructor; larger products enter the established general implementation.
 * Two heap words form their complete double-word product in registers and
 * share canonical result construction without temporary owners or views.
 * Normalised negative two-word captures keep their by-value digits in the unpublished
 * result slot across allocation, retaining only its address in a saved register.
 * Their sole sign and exact width initialise fixed metadata without another selector.
 * Temporary scopes retain the portable registration and failure policy.
 * Borrowed normalised spans use one final owner and bounded head/tail packets
 * for three through eight words; larger spans share the general copy kernel.
 * sign changes and clones avoid intermediate C structure-return frames.
 * Two-word negative spans share that same by-value constructor instead of a C copy fallback.
 * Balanced three-word sums and differences capture all digits before aliased
 * stores and use one carry or borrow chain, retaining checked growth in C.
 * Larger magnitudes combined with up to three words resolve the carry/borrow before
 * publishing their known length and tail-calling the shared copy kernel.
 * Their short prefixes share the same propagation and high-span copy tails.
 * General same/opposite-effective-sign combinations retain one result pointer
 * across their word-kernel call. Unproved capacities preserve original input
 * order for the complete C fallback; doubling and exact cancellation remain fast paths.
 * At the one-KiB allocation-class boundary, shared construction separates the owner
 * and digit spans. Existing ownership flags preserve ordinary cleanup and all alias rules.
 */
    .text
    .p2align 4
    .globl numz_add_triple_values
    .hidden numz_add_triple_values
    .type numz_add_triple_values, @function
numz_add_triple_values:
    .cfi_startproc
    endbr64
    movzbl 31(%rsi), %r8d
    sarb $6, %r8b
    movl %ecx, %r9d
    xorl %r10d, %r10d
    cmpb %cl, %r8b
    sete %r10b
    addl $3, %r10d
    movq 24(%rdi), %rax
    shlq $3, %rax
    shrq $3, %rax
    cmpq %r10, %rax
    jb numz_add_triple_values_fallback
    movq 8(%rsi), %rsi
    movq 8(%rdx), %rdx
    movq (%rsi), %rax
    movq 8(%rsi), %r10
    movq 16(%rsi), %r11
    movq (%rdx), %rcx
    movq 8(%rdx), %rsi
    movq 16(%rdx), %rdx
    cmpb %r9b, %r8b
    jne .Ltriple_difference
    addq %rcx, %rax
    adcq %rsi, %r10
    adcq %rdx, %r11
    jnc .Ltriple_normalise
    movq 8(%rdi), %rdx
    movq $1, 24(%rdx)
    movl $4, %r9d
    jmp .Ltriple_publish
.Ltriple_difference:
    subq %rcx, %rax
    sbbq %rsi, %r10
    sbbq %rdx, %r11
    cmovbq %r9, %r8
    sbbq %rcx, %rcx
    xorq %rcx, %rax
    xorq %rcx, %r10
    xorq %rcx, %r11
    subq %rcx, %rax
    sbbq %rcx, %r10
    sbbq %rcx, %r11
.Ltriple_normalise:
    movl $3, %r9d
    testq %r11, %r11
    jnz .Ltriple_publish
    decl %r9d
    testq %r10, %r10
    jnz .Ltriple_publish
    decl %r9d
    testq %rax, %rax
    jnz .Ltriple_publish
    xorl %r9d, %r9d
    xorl %r8d, %r8d
.Ltriple_publish:
    movq 8(%rdi), %rdx
    movq %rax, (%rdx)
    movq %r10, 8(%rdx)
    movq %r11, 16(%rdx)
    movq %r9, 16(%rdi)
    movzbl 31(%rdi), %ecx
    andl $63, %ecx
    shll $6, %r8d
    orl %ecx, %r8d
    movb %r8b, 31(%rdi)
    movl $1, %eax
    ret
    .cfi_endproc
    .size numz_add_triple_values, .-numz_add_triple_values

    .p2align 4
    .globl numz_multiply_values
    .hidden numz_multiply_values
    .type numz_multiply_values, @function
numz_multiply_values:
    .cfi_startproc
    endbr64
    cmpq $1, 16(%rsi)
    je .Lmultiply_values_word
    cmpq $1, 16(%rdi)
    jne .Lmultiply_values_two
    movq %rdi, %r9
    movq %rsi, %rdi
    movq %r9, %rsi
.Lmultiply_values_word:
    movq 16(%rdi), %r8
    cmpq $2, %r8
    jb numz_multiply_values_fallback
    je numz_multiply_pair_values
    movq 8(%rsi), %rcx
    movq (%rcx), %rcx
    cmpq $1, %rcx
    je .Lmultiply_values_unit
    movq 24(%rdx), %rax
    shlq $3, %rax
    shrq $3, %rax
    leaq 1(%r8), %r9
    cmpq %r9, %rax
    jb numz_multiply_values_fallback
    movzbl 31(%rdi), %eax
    xorb 31(%rsi), %al
    andl $128, %eax
    orl $64, %eax
    movzbl 31(%rdx), %r10d
    andl $63, %r10d
    orl %r10d, %eax
    movq 8(%rdi), %rsi
    movq 8(%rdx), %rdi
    movb %al, 31(%rdx)
    movq %r9, 16(%rdx)
    cmpq $4, %r8
    je .Lmultiply_values_four_word
    pushq %rdx
    .cfi_adjust_cfa_offset 8
    movq %r8, %rdx
    call numz_words_mul_word
    popq %rdx
    .cfi_adjust_cfa_offset -8
    cmpq $1, %rax
    sbbq $0, 16(%rdx)
    movl $1, %eax
    ret
.Lmultiply_values_four_word:
    /* Four normalised digits need no separate kernel frame. Capture the
     * multiplier before any aliased stores; carry pairs retain the exact
     * fifth digit and the already proved capacity, sign and owner policy. */
    movq %rdx, %r10
    movq %rcx, %r8
    movq (%rsi), %rax
    mulq %r8
    movq %rax, %rcx
    movq %rdx, %r11
    movq 8(%rsi), %rax
    mulq %r8
    addq %r11, %rax
    adcq $0, %rdx
    movq %rcx, (%rdi)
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
    movq %rdx, 32(%rdi)
    cmpq $1, %rdx
    sbbq $0, 16(%r10)
    movl $1, %eax
    ret
.Lmultiply_values_unit:
    /* A unit changes only the sign and needs no extra carry word or C retry frame. */
    movq 24(%rdx), %rax
    shlq $3, %rax
    shrq $3, %rax
    cmpq %r8, %rax
    jb numz_multiply_values_fallback
    movzbl 31(%rdi), %r9d
    xorb 31(%rsi), %r9b
    andl $128, %r9d
    orl $64, %r9d
    movzbl 31(%rdx), %eax
    andl $63, %eax
    orl %r9d, %eax
    movb %al, 31(%rdx)
    movq %r8, 16(%rdx)
    movq 8(%rdi), %rsi
    movq 8(%rdx), %rdi
    movq %r8, %rdx
    jmp numz_words_copy
.Lmultiply_values_two:
    cmpq $2, 16(%rsi)
    je .Lmultiply_values_two_sorted
    cmpq $2, 16(%rdi)
    jne numz_multiply_values_fallback
    movq %rdi, %r9
    movq %rsi, %rdi
    movq %r9, %rsi
.Lmultiply_values_two_sorted:
    movq 16(%rdi), %r8
    cmpq $2, %r8
    jb numz_multiply_values_fallback
    je numz_multiply_pair_values
    movq 24(%rdx), %rax
    shlq $3, %rax
    shrq $3, %rax
    leaq 2(%r8), %r9
    cmpq %r9, %rax
    jb numz_multiply_values_fallback
    movzbl 31(%rdi), %eax
    xorb 31(%rsi), %al
    andl $128, %eax
    orl $64, %eax
    movzbl 31(%rdx), %r10d
    andl $63, %r10d
    orl %r10d, %eax
    movq 8(%rsi), %rcx
    movq 8(%rdi), %rsi
    movq 8(%rdx), %rdi
    movb %al, 31(%rdx)
    leaq 16(%rdx), %r10
    movq %r8, %rdx
    movq %r10, %r8
    jmp numz_words_mul_two
    .cfi_endproc
    .size numz_multiply_values, .-numz_multiply_values

/* Normalised borrowed spans share a single final allocation and the existing copy kernel.
 * Scoped and narrow owners retain the portable registration and capacity policy. */
    .p2align 4
    .globl numz_owned_words
    .hidden numz_owned_words
    .type numz_owned_words, @function
numz_owned_words:
    .cfi_startproc
    endbr64
    cmpq $3, %rdx
    jb .Lowned_words_short
    movabsq $0x1ffffffffffffffb, %rax
    cmpq %rax, %rdx
    ja numz_owned_words_fallback
    movq num_scope_current@gottpoff(%rip), %rax
    cmpq $0, %fs:(%rax)
    jne numz_owned_words_fallback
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
    movzbl %cl, %r13d
    leal 1(%r13,%r13), %r13d
    shlq $62, %r13
    orq %rdx, %r13
    leaq -126(%rdx), %rax
    cmpq $3, %rax
    jbe .Lowned_words_split
    leaq 32(,%rdx,8), %rdi
    call num_owned_allocate
    testq %rax, %rax
    jz .Lowned_words_failed
    movq $0, (%rax)
    leaq 32(%rax), %rdi
    movq %rdi, 8(%rax)
.Lowned_words_metadata:
    movq %r13, %rdx
    shlq $3, %rdx
    shrq $3, %rdx
    movq %rdx, 16(%rax)
    movq %r13, 24(%rax)
    movq %rax, %xmm0
    movups %xmm0, (%rbx)
    leaq number_numz_backend(%rip), %rax
    movq %rax, 16(%rbx)
    movq %r12, %rsi
    cmpq $4, %rdx
    jbe .Lowned_words_four
    cmpq $8, %rdx
    ja .Lowned_words_copy
    movdqu 16(%rsi), %xmm0
    movdqu -32(%rsi,%rdx,8), %xmm1
    movups %xmm0, 16(%rdi)
    movups %xmm1, -32(%rdi,%rdx,8)
.Lowned_words_four:
    /* Overlapping head/tail packets cover the proved three-to-eight-word span. */
    movdqu (%rsi), %xmm0
    movdqu -16(%rsi,%rdx,8), %xmm1
    movups %xmm0, (%rdi)
    movups %xmm1, -16(%rdi,%rdx,8)
    jmp .Lowned_words_return
.Lowned_words_copy:
    call numz_words_copy
.Lowned_words_return:
    .cfi_remember_state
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
    .cfi_restore_state
.Lowned_words_split:
    movq %rdx, %rdi
    call numz_value_new_split
    testq %rax, %rax
    jz .Lowned_words_failed
    btsq $61, %r13
    movq 8(%rax), %rdi
    jmp .Lowned_words_metadata
.Lowned_words_failed:
    pxor %xmm0, %xmm0
    movups %xmm0, (%rbx)
    movq $0, 16(%rbx)
    jmp .Lowned_words_return
    .cfi_endproc
    .size numz_owned_words, .-numz_owned_words

    .p2align 4
    .type .Lowned_words_short, @function
.Lowned_words_short:
    .cfi_startproc
    cmpq $2, %rdx
    jne numz_owned_words_fallback
    testb %cl, %cl
    jz numz_owned_words_fallback
    movq 8(%rsi), %rdx
    movq (%rsi), %rsi
    jmp numz_owned_negative_pair
    .cfi_endproc
    .size .Lowned_words_short, .-.Lowned_words_short

    .p2align 4
    .globl numz_owned_negative_pair
    .hidden numz_owned_negative_pair
    .type numz_owned_negative_pair, @function
numz_owned_negative_pair:
    .cfi_startproc
    endbr64
    movq num_scope_current@gottpoff(%rip), %rax
    cmpq $0, %fs:(%rax)
    jne numz_owned_negative_pair_fallback
    pushq %rbx
    .cfi_adjust_cfa_offset 8
    .cfi_offset %rbx, -16
    movq %rdi, %rbx
    movq %rsi, (%rdi)
    movq %rdx, 8(%rdi)
    movl $48, %edi
    call num_owned_allocate
    testq %rax, %rax
    jz .Lowned_pair_failed
    movdqu (%rbx), %xmm0
    movups %xmm0, 32(%rax)
    movq $0, (%rax)
    leaq 32(%rax), %rdx
    movq %rdx, 8(%rax)
    movq $2, 16(%rax)
    movabsq $0xc000000000000002, %rdx
    movq %rdx, 24(%rax)
    movq %rax, %xmm0
    movups %xmm0, (%rbx)
    leaq number_numz_backend(%rip), %rax
    movq %rax, 16(%rbx)
    jmp .Lowned_pair_return
.Lowned_pair_failed:
    pxor %xmm0, %xmm0
    movups %xmm0, (%rbx)
    movq $0, 16(%rbx)
.Lowned_pair_return:
    movq %rbx, %rax
    popq %rbx
    .cfi_adjust_cfa_offset -8
    .cfi_restore %rbx
    ret
    .cfi_endproc
    .size numz_owned_negative_pair, .-numz_owned_negative_pair

    .p2align 4
    .globl numz_add_pair_values
    .hidden numz_add_pair_values
    .type numz_add_pair_values, @function
numz_add_pair_values:
    .cfi_startproc
    endbr64
    movzbl 31(%rsi), %r8d
    sarb $6, %r8b
    cmpb %cl, %r8b
    jne .Lpair_capacity_ready
    /* A sufficient low32 capacity proof retains the full fallback for huge capacities. */
    cmpl $3, 24(%rdi)
    jb numz_add_pair_values_fallback
.Lpair_capacity_ready:
    movl %ecx, %r9d
    movq 16(%rsi), %r10
    movq 16(%rdx), %r11
    movq 8(%rsi), %rsi
    movq 8(%rdx), %rdx
    cmpq $2, %r10
    jne .Lpair_left_short
    movq (%rsi), %rax
    movq 8(%rsi), %r10
.Lpair_right_load:
    cmpq $2, %r11
    jne .Lpair_right_short
    movq (%rdx), %rcx
    movq 8(%rdx), %r11
.Lpair_calculate:
    cmpb %r9b, %r8b
    jne .Lpair_difference
    addq %rcx, %rax
    adcq %r11, %r10
    jc .Lpair_overflow
    movl $2, %r11d
    cmpq $1, %r10
    sbbq $0, %r11
    jmp .Lpair_publish
.Lpair_overflow:
    movq 8(%rdi), %rdx
    movq $1, 16(%rdx)
    movl $3, %r11d
    jmp .Lpair_publish
.Lpair_difference:
    subq %rcx, %rax
    sbbq %r11, %r10
    cmovbq %r9, %r8
    sbbq %rcx, %rcx
    xorq %rcx, %rax
    xorq %rcx, %r10
    subq %rcx, %rax
    sbbq %rcx, %r10
    movl $2, %r11d
    testq %r10, %r10
    jnz .Lpair_publish
    movl $1, %r11d
    testq %rax, %rax
    jnz .Lpair_publish
    xorl %r11d, %r11d
    xorl %r8d, %r8d
.Lpair_publish:
    movq 8(%rdi), %rdx
    movq %rax, (%rdx)
    movq %r10, 8(%rdx)
    movq %r11, 16(%rdi)
    movzbl 31(%rdi), %ecx
    andl $63, %ecx
    shll $6, %r8d
    orl %ecx, %r8d
    movb %r8b, 31(%rdi)
    movl $1, %eax
    ret
.Lpair_left_short:
    xorl %ecx, %ecx
    testq %r10, %r10
    jz .Lpair_left_empty
    movq (%rsi), %rcx
.Lpair_left_empty:
    /* The other input has two significant words, proving magnitude order.
     * Its effective sign becomes the result sign; keep the original sign
     * comparison in flags across the move, without a register exchange. */
    movq (%rdx), %rax
    movq 8(%rdx), %r10
    cmpb %r9b, %r8b
    movl %r9d, %r8d
    je .Lpair_ordered_sum
    jmp .Lpair_ordered_difference
.Lpair_right_short:
    xorl %ecx, %ecx
    testq %r11, %r11
    jz .Lpair_right_empty
    movq (%rdx), %rcx
.Lpair_right_empty:
    /* The left input is already the proved larger two-word magnitude. */
.Lpair_ordered_calculate:
    cmpb %r9b, %r8b
    jne .Lpair_ordered_difference
.Lpair_ordered_sum:
    addq %rcx, %rax
    adcq $0, %r10
    jc .Lpair_overflow
    movl $2, %r11d
    jmp .Lpair_publish
.Lpair_ordered_difference:
    subq %rcx, %rax
    sbbq $0, %r10
    movl $2, %r11d
    cmpq $1, %r10
    sbbq $0, %r11
    jmp .Lpair_publish
    .cfi_endproc
    .size numz_add_pair_values, .-numz_add_pair_values

.text
.hidden num_owned_allocate
.hidden num_owned_release
    .p2align 4
    .globl numz_combine_short_values
    .hidden numz_combine_short_values
    .type numz_combine_short_values, @function
numz_combine_short_values:
    .cfi_startproc
    endbr64
    testq %r9, %r9
    jz numz_combine_short_values_fallback
    movq 16(%rsi), %r10
    movzbl %r8b, %r11d
    addq %r10, %r11
    /* A sufficient low capacity proof delegates every unproved full-size case. */
    movl 24(%rdi), %eax
    cmpq %r11, %rax
    jb numz_combine_short_values_fallback
    movzbl 31(%rdi), %r11d
    andl $63, %r11d
    shll $6, %ecx
    orl %ecx, %r11d
    movb %r11b, 31(%rdi)
    cmpq $5, %r10
    ja .Lshort_owner_general
    /* The owner and the private interface establish the minimum of three words. */
    cmpq $1, %r9
    jne .Lshort_owner_check_two
    testb %r8b, %r8b
    movq 8(%rdi), %r8
    movq 8(%rsi), %rsi
    movq 8(%rdx), %rdx
    leaq -3(%r10), %rcx
    jz .Lshort_owner_local_subtract
    movq (%rsi), %rax
    addq (%rdx), %rax
    movq %rax, (%r8)
    movq 8(%rsi), %rax
    adcq $0, %rax
    movq %rax, 8(%r8)
    movq 16(%rsi), %rax
    adcq $0, %rax
    movq %rax, 16(%r8)
    decq %rcx
    js .Lshort_owner_local_add_done
    movq 24(%rsi), %rax
    adcq $0, %rax
    movq %rax, 24(%r8)
    decq %rcx
    js .Lshort_owner_local_add_done
    movq 32(%rsi), %rax
    adcq $0, %rax
    movq %rax, 32(%r8)
.Lshort_owner_local_add_done:
    jnc .Lshort_owner_local_publish
    movq $1, (%r8,%r10,8)
    incq %r10
.Lshort_owner_local_publish:
    movq %r10, 16(%rdi)
    movl $1, %eax
    ret
.Lshort_owner_local_subtract:
    movq (%rsi), %rax
    subq (%rdx), %rax
    movq %rax, (%r8)
    movq 8(%rsi), %rax
    sbbq $0, %rax
    movq %rax, 8(%r8)
    movq 16(%rsi), %rax
    sbbq $0, %rax
    movq %rax, 16(%r8)
    decq %rcx
    js .Lshort_owner_local_normalise
    movq 24(%rsi), %rax
    sbbq $0, %rax
    movq %rax, 24(%r8)
    decq %rcx
    js .Lshort_owner_local_normalise
    movq 32(%rsi), %rax
    sbbq $0, %rax
    movq %rax, 32(%r8)
.Lshort_owner_local_normalise:
    /* Every incoming arithmetic path retains its highest written digit in RAX. */
    testq %rax, %rax
    jnz .Lshort_owner_local_publish
    decq %r10
    movq -8(%r8,%r10,8), %rax
    jmp .Lshort_owner_local_normalise
.Lshort_owner_general:
    cmpq $1, %r9
    je .Lshort_owner_word
    jmp .Lshort_owner_prefix
.Lshort_owner_check_two:
    cmpq $2, %r9
    jne .Lshort_owner_three
    testb %r8b, %r8b
    movq 8(%rdi), %r8
    movq 8(%rsi), %rsi
    movq 8(%rdx), %rdx
    movq (%rdx), %r11
    movq 8(%rdx), %r9
    leaq -3(%r10), %rcx
    jz .Lshort_owner_two_subtract
    movq (%rsi), %rax
    addq %r11, %rax
    movq %rax, (%r8)
    movq 8(%rsi), %rax
    adcq %r9, %rax
    movq %rax, 8(%r8)
    movq 16(%rsi), %rax
    adcq $0, %rax
    movq %rax, 16(%r8)
    decq %rcx
    js .Lshort_owner_local_add_done
    movq 24(%rsi), %rax
    adcq $0, %rax
    movq %rax, 24(%r8)
    decq %rcx
    js .Lshort_owner_local_add_done
    movq 32(%rsi), %rax
    adcq $0, %rax
    movq %rax, 32(%r8)
    jmp .Lshort_owner_local_add_done
.Lshort_owner_two_subtract:
    movq (%rsi), %rax
    subq %r11, %rax
    movq %rax, (%r8)
    movq 8(%rsi), %rax
    sbbq %r9, %rax
    movq %rax, 8(%r8)
    movq 16(%rsi), %rax
    sbbq $0, %rax
    movq %rax, 16(%r8)
    decq %rcx
    js .Lshort_owner_local_normalise
    movq 24(%rsi), %rax
    sbbq $0, %rax
    movq %rax, 24(%r8)
    decq %rcx
    js .Lshort_owner_local_normalise
    movq 32(%rsi), %rax
    sbbq $0, %rax
    movq %rax, 32(%r8)
    jmp .Lshort_owner_local_normalise
.Lshort_owner_three:
    testb %r8b, %r8b
    movq 8(%rdi), %r8
    movq 8(%rsi), %rsi
    movq 8(%rdx), %rdx
    movq (%rdx), %r11
    movq 8(%rdx), %r9
    movq 16(%rdx), %rdx
    leaq -4(%r10), %rcx
    jz .Lshort_owner_three_subtract
    movq (%rsi), %rax
    addq %r11, %rax
    movq %rax, (%r8)
    movq 8(%rsi), %rax
    adcq %r9, %rax
    movq %rax, 8(%r8)
    movq 16(%rsi), %rax
    adcq %rdx, %rax
    movq %rax, 16(%r8)
    movq 24(%rsi), %rax
    adcq $0, %rax
    movq %rax, 24(%r8)
    decq %rcx
    js .Lshort_owner_local_add_done
    movq 32(%rsi), %rax
    adcq $0, %rax
    movq %rax, 32(%r8)
    jmp .Lshort_owner_local_add_done
.Lshort_owner_three_subtract:
    movq (%rsi), %rax
    subq %r11, %rax
    movq %rax, (%r8)
    movq 8(%rsi), %rax
    sbbq %r9, %rax
    movq %rax, 8(%r8)
    movq 16(%rsi), %rax
    sbbq %rdx, %rax
    movq %rax, 16(%r8)
    movq 24(%rsi), %rax
    sbbq $0, %rax
    movq %rax, 24(%r8)
    decq %rcx
    js .Lshort_owner_local_normalise
    movq 32(%rsi), %rax
    sbbq $0, %rax
    movq %rax, 32(%r8)
    jmp .Lshort_owner_local_normalise
.Lshort_owner_prefix:
    /* Capture the short input before any exact destination alias is written.
     * Copy the untouched high span as soon as its incoming carry is clear;
     * the existing word tail owns propagation and final normalisation. */
    movzbl %r8b, %ecx
    movq 8(%rdi), %r8
    movq 8(%rsi), %rsi
    movq 8(%rdx), %rdx
    cmpq $2, %r9
    jne .Lshort_owner_prefix_three
.Lshort_owner_prefix_two:
    xorl %r9d, %r9d
    jmp .Lshort_owner_prefix_ready
.Lshort_owner_prefix_three:
    movq 16(%rdx), %r9
.Lshort_owner_prefix_ready:
    testl %ecx, %ecx
    /* Preload independent large digits before the flag chain; all short
     * reads finish before the first store, including exact output aliases. */
    movq (%rsi), %rcx
    movq 8(%rsi), %r11
    movq 16(%rsi), %rax
    jz .Lshort_owner_prefix_subtract
    addq (%rdx), %rcx
    adcq 8(%rdx), %r11
    adcq %r9, %rax
    movq %rcx, (%r8)
    movq %r11, 8(%r8)
    movq %rax, 16(%r8)
    movl $3, %r9d
    jnc .Lshort_owner_word_copy
    /* This general prefix has at least six words: its fourth cannot exhaust the span. */
    movq 24(%rsi), %rax
    addq $1, %rax
    movq %rax, 24(%r8)
    movl $4, %r9d
    jnc .Lshort_owner_word_copy
    leaq -4(%r10), %rcx
    jmp .Lshort_owner_word_add_carry
.Lshort_owner_prefix_subtract:
    subq (%rdx), %rcx
    sbbq 8(%rdx), %r11
    sbbq %r9, %rax
    movq %rcx, (%r8)
    movq %r11, 8(%r8)
    movq %rax, 16(%r8)
    movl $3, %r9d
    jnc .Lshort_owner_word_copy
    movq 24(%rsi), %rax
    subq $1, %rax
    movq %rax, 24(%r8)
    movl $4, %r9d
    jnc .Lshort_owner_word_copy
    leaq -4(%r10), %rcx
    jmp .Lshort_owner_word_sub_borrow
.Lshort_owner_word:
    testb %r8b, %r8b
    movq 8(%rdi), %r8
    movq 8(%rsi), %rsi
    movq 8(%rdx), %rdx
    movq (%rdx), %r11
    jz .Lshort_owner_word_subtract
    movq (%rsi), %rax
    addq %r11, %rax
    movq %rax, (%r8)
    movq 8(%rsi), %rax
    adcq $0, %rax
    movq %rax, 8(%r8)
    movl $2, %r9d
    jnc .Lshort_owner_word_copy
    leaq -2(%r10), %rcx
.Lshort_owner_word_add_carry:
    movq (%rsi,%r9,8), %rax
    adcq $0, %rax
    movq %rax, (%r8,%r9,8)
    leaq 1(%r9), %r9
    decq %rcx
    jz .Lshort_owner_local_add_done
    jnc .Lshort_owner_word_copy
    jmp .Lshort_owner_word_add_carry
.Lshort_owner_word_subtract:
    movq (%rsi), %rax
    subq %r11, %rax
    movq %rax, (%r8)
    movq 8(%rsi), %rax
    sbbq $0, %rax
    movq %rax, 8(%r8)
    movl $2, %r9d
    jnc .Lshort_owner_word_copy
    leaq -2(%r10), %rcx
.Lshort_owner_word_sub_borrow:
    movq (%rsi,%r9,8), %rax
    sbbq $0, %rax
    movq %rax, (%r8,%r9,8)
    leaq 1(%r9), %r9
    decq %rcx
    jz .Lshort_owner_local_normalise
    jnc .Lshort_owner_word_copy
    jmp .Lshort_owner_word_sub_borrow
.Lshort_owner_word_copy:
    /* A clear carry/borrow leaves the normalised high span untouched. */
    cmpq %rsi, %r8
    je .Lshort_owner_local_publish
    movq %r10, 16(%rdi)
    leaq (%rsi,%r9,8), %rsi
    leaq (%r8,%r9,8), %rdi
    movq %r10, %rdx
    subq %r9, %rdx
    jmp numz_words_copy
    .cfi_endproc
    .size numz_combine_short_values, .-numz_combine_short_values
    .text
    .p2align 4
    .globl numz_multiply_pair_values
    .hidden numz_multiply_pair_values
    .type numz_multiply_pair_values, @function
numz_multiply_pair_values:
    .cfi_startproc
    endbr64
    movq 16(%rsi), %rcx
    movq 24(%rdx), %rax
    shlq $3, %rax
    shrq $3, %rax
    leaq 2(%rcx), %r9
    cmpq %r9, %rax
    jb numz_multiply_pair_values_fallback
    movzbl 31(%rdi), %r8d
    xorb 31(%rsi), %r8b
    andl $128, %r8d
    orl $64, %r8d
    movzbl 31(%rdx), %eax
    andl $63, %eax
    orl %r8d, %eax
    movb %al, 31(%rdx)
    movq %r9, 16(%rdx)
    pushq %rdx
    .cfi_adjust_cfa_offset 8
    movq 8(%rdi), %r8
    movq 8(%rsi), %rsi
    movq 8(%rdx), %rdi
    movq %rsi, %rdx
    movq %r8, %rsi
    cmpq $1, %rcx
    je .Lproduct_pair_word
    movq (%rdx), %r10
    movq 8(%rdx), %r11
    movq (%rsi), %r8
    movq 8(%rsi), %r9
    movq %r8, %rax
    mulq %r10
    movq %rax, (%rdi)
    movq %rdx, %rcx
    movq %r9, %rax
    mulq %r10
    addq %rcx, %rax
    adcq $0, %rdx
    movq %rax, %rsi
    movq %rdx, %rcx
    movq %r8, %rax
    mulq %r11
    addq %rsi, %rax
    adcq $0, %rdx
    movq %rax, 8(%rdi)
    addq %rdx, %rcx
    setc %sil
    movzbl %sil, %esi
    movq %r9, %rax
    mulq %r11
    addq %rcx, %rax
    adcq %rsi, %rdx
    movq %rax, 16(%rdi)
    movq %rdx, 24(%rdi)
.Lproduct_pair_publish:
    popq %rdi
    .cfi_adjust_cfa_offset -8
    cmpq $1, %rdx
    sbbq $0, 16(%rdi)
    movl $1, %eax
    ret
.Lproduct_pair_word:
    .cfi_adjust_cfa_offset 8
    movq (%rdx), %r10
    movq (%rsi), %r8
    movq 8(%rsi), %r9
    movq %r8, %rax
    mulq %r10
    movq %rax, (%rdi)
    movq %rdx, %rcx
    movq %r9, %rax
    mulq %r10
    addq %rcx, %rax
    adcq $0, %rdx
    movq %rax, 8(%rdi)
    movq %rdx, 16(%rdi)
    jmp .Lproduct_pair_publish
    .cfi_endproc
    .size numz_multiply_pair_values, .-numz_multiply_pair_values

.text
.p2align 4
.globl numz_add_owned
.hidden numz_add_owned
.type numz_add_owned, @function
numz_add_owned:
    .cfi_startproc
    endbr64
    xorl %ecx, %ecx
    jmp .Lowned_combine
    .cfi_endproc
.size numz_add_owned, .-numz_add_owned

.p2align 4
.globl numz_sub_owned
.hidden numz_sub_owned
.type numz_sub_owned, @function
numz_sub_owned:
    .cfi_startproc
    endbr64
    movl $1, %ecx
.Lowned_combine:
    leaq number_numz_backend(%rip), %rax
    cmpq %rax, 16(%rsi)
    jne .Lowned_combine_mixed_left
    cmpq %rax, 16(%rdx)
    jne .Lowned_combine_mixed_right
    movq num_scope_current@gottpoff(%rip), %rax
    cmpq $0, %fs:(%rax)
    jne .Lowned_combine_fallback
    movq (%rsi), %r8
    movq (%rdx), %r9
    movq 16(%r8), %r10
    movq 16(%r9), %r11
    testq %r10, %r10
    jz .Lowned_combine_fallback
    testq %r11, %r11
    jz .Lowned_combine_fallback
    movq %r10, %rax
    cmpq %r11, %rax
    cmovb %r11, %rax
    cmpq $2, %rax
    jbe .Lowned_combine_bounded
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
    subq $8, %rsp
    .cfi_adjust_cfa_offset 8
    movq %rdi, %r12
    movq %r8, %r13
    movq %r9, %r14
    movq %rax, %r15
    movzbl 31(%r13), %ebp
    shrl $7, %ebp
    movzbl 31(%r14), %eax
    shrl $7, %eax
    xorl %ecx, %eax
    xorl %ebp, %eax
    testl %eax, %eax
    jnz .Lowned_combine_difference
    cmpq %r11, %r10
    jae .Lowned_combine_allocate
    xchgq %r13, %r14
    jmp .Lowned_combine_allocate
.Lowned_combine_difference:
    orl $2, %ebp
    cmpq %r11, %r10
    ja .Lowned_combine_allocate
    jb .Lowned_combine_swap
    movq 8(%r13), %rsi
    movq 8(%r14), %rdx
.Lowned_combine_compare:
    decq %r10
    movq (%rsi,%r10,8), %rax
    cmpq (%rdx,%r10,8), %rax
    ja .Lowned_combine_allocate
    jb .Lowned_combine_swap
    testq %r10, %r10
    jnz .Lowned_combine_compare
    pxor %xmm0, %xmm0
    movups %xmm0, (%r12)
    leaq number_primitive_backends(%rip), %rax
    movq %rax, 16(%r12)
    jmp .Lowned_combine_return
.Lowned_combine_swap:
    xchgq %r13, %r14
    xorl $1, %ebp
.Lowned_combine_allocate:
    movl %ebp, %eax
    shrl $1, %eax
    xorl $1, %eax
    addq %r15, %rax
    movq %rax, (%rsp)
    cmpq $126, %rax
    jae .Lowned_combine_large_allocation
.Lowned_combine_malloc:
    leaq 32(,%rax,8), %rdi
    call num_owned_allocate
    testq %rax, %rax
    jz .Lowned_combine_failed
    movq %rax, %rbx
    movq $0, (%rax)
    leaq 32(%rax), %rdi
    movq %rdi, 8(%rax)
.Lowned_combine_metadata:
    movl %ebp, %edx
    andl $1, %edx
    leaq 1(,%rdx,2), %rdx
    shlq $62, %rdx
    orq (%rsp), %rdx
    movq %rdx, 24(%rax)
    movq 8(%r13), %rsi
    movq 8(%r14), %rdx
    movq 16(%r13), %rcx
    movq 16(%r14), %r8
    testl $2, %ebp
    jnz .Lowned_combine_subtract
    cmpq %rcx, %r8
    je .Lowned_combine_equal_sum
    call numz_words_add_magnitude
    jmp .Lowned_combine_publish
.Lowned_combine_subtract:
    call numz_words_sub_magnitude
.Lowned_combine_publish:
    movq %rax, 16(%rbx)
    cmpq $2, %rax
    jbe .Lowned_combine_compact
    movq %rbx, (%r12)
    movq $0, 8(%r12)
    leaq number_numz_backend(%rip), %rax
    movq %rax, 16(%r12)
    jmp .Lowned_combine_return
.Lowned_combine_compact:
    movq %r12, %rdi
    movq %rbx, %rsi
    call numz_compact_owned
.Lowned_combine_return:
    .cfi_remember_state
    movq %r12, %rax
    addq $8, %rsp
    .cfi_adjust_cfa_offset -8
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
    .cfi_restore_state
.Lowned_combine_equal_sum:
    call numz_words_add
    movq 8(%rbx), %rdx
    movq %rax, (%rdx,%r15,8)
    addq %r15, %rax
    jmp .Lowned_combine_publish
.Lowned_combine_large_allocation:
    cmpq $129, %rax
    jbe .Lowned_combine_split
    movabsq $0x1ffffffffffffffb, %rdx
    cmpq %rdx, %rax
    ja .Lowned_combine_overflow
    jmp .Lowned_combine_malloc
.Lowned_combine_split:
    movq %rax, %rdi
    call numz_value_new_split
    testq %rax, %rax
    jz .Lowned_combine_failed
    movq %rax, %rbx
    movq 8(%rax), %rdi
    btsq $61, (%rsp)
    jmp .Lowned_combine_metadata
.Lowned_combine_overflow:
    call __errno_location@PLT
    movl $75, (%rax)
.Lowned_combine_failed:
    pxor %xmm0, %xmm0
    movups %xmm0, (%r12)
    movq $0, 16(%r12)
    jmp .Lowned_combine_return
.Lowned_combine_fallback:
    .cfi_def_cfa_offset 8
    .cfi_restore %rbx
    .cfi_restore %rbp
    .cfi_restore %r12
    .cfi_restore %r13
    .cfi_restore %r14
    .cfi_restore %r15
    testl %ecx, %ecx
    jnz numz_sub_owned_fallback
    jmp numz_add_owned_fallback
.Lowned_combine_mixed_left:
    cmpq %rax, 16(%rdx)
    jne .Lowned_combine_primitive_pair
    movq num_scope_current@gottpoff(%rip), %r10
    cmpq $0, %fs:(%r10)
    jne .Lowned_combine_fallback
    leaq number_primitive_backends+6*256(%rip), %r10
    cmpq %r10, 16(%rsi)
    je .Lowned_mixed_left_type
    addq $256, %r10
    cmpq %r10, 16(%rsi)
    jne .Lowned_combine_fallback
.Lowned_mixed_left_type:
    movq (%rdx), %rax
    movq 16(%rax), %r11
    testq %r11, %r11
    jz .Lowned_combine_fallback
    cmpq $2, %r11
    ja .Lowned_combine_fallback
    movzbl 31(%rax), %r9d
    shrl $7, %r9d
    xorl %r9d, %ecx
    movq 8(%rax), %rax
    movq (%rax), %r10
    xorl %r9d, %r9d
    cmpq $2, %r11
    jb .Lowned_mixed_left_load
    movq 8(%rax), %r9
.Lowned_mixed_left_load:
    movq 16(%rsi), %r11
    movq 8(%rsi), %r8
    movq (%rsi), %rdx
    xorl %esi, %esi
    leaq number_primitive_backends+7*256(%rip), %rax
    cmpq %rax, %r11
    jne .Lowned_bounded_calculate
    testq %r8, %r8
    jns .Lowned_bounded_calculate
    movl $1, %esi
    negq %rdx
    movq $0, %rax
    sbbq %r8, %rax
    movq %rax, %r8
    jmp .Lowned_bounded_calculate
.Lowned_combine_mixed_right:
    movq num_scope_current@gottpoff(%rip), %r10
    cmpq $0, %fs:(%r10)
    jne .Lowned_combine_fallback
    leaq number_primitive_backends+6*256(%rip), %r10
    cmpq %r10, 16(%rdx)
    je .Lowned_mixed_right_type
    addq $256, %r10
    cmpq %r10, 16(%rdx)
    jne .Lowned_combine_fallback
.Lowned_mixed_right_type:
    movq (%rsi), %rax
    movq 16(%rax), %r11
    testq %r11, %r11
    jz .Lowned_combine_fallback
    cmpq $2, %r11
    ja .Lowned_combine_fallback
    movzbl 31(%rax), %esi
    shrl $7, %esi
    movq 8(%rax), %rax
    movq (%rax), %r10
    xorl %r8d, %r8d
    cmpq $2, %r11
    jb .Lowned_mixed_right_load
    movq 8(%rax), %r8
.Lowned_mixed_right_load:
    movq 16(%rdx), %r11
    movq (%rdx), %rax
    movq 8(%rdx), %r9
    movq %r10, %rdx
    movq %rax, %r10
    leaq number_primitive_backends+7*256(%rip), %rax
    cmpq %rax, %r11
    jne .Lowned_bounded_calculate
    testq %r9, %r9
    jns .Lowned_bounded_calculate
    xorl $1, %ecx
    negq %r10
    movq $0, %rax
    sbbq %r9, %rax
    movq %rax, %r9
    jmp .Lowned_bounded_calculate
.Lowned_combine_primitive_pair:
    movq 16(%rsi), %rax
    movl 32(%rax), %r10d
    subl $2, %r10d
    cmpl $7, %r10d
    ja .Lowned_combine_fallback
    movq 16(%rdx), %rax
    movl 32(%rax), %r10d
    subl $2, %r10d
    cmpl $7, %r10d
    ja .Lowned_combine_fallback
    movl %ecx, %r11d
    movq (%rdx), %r10
    movq 8(%rdx), %r9
    cmpb $0, 38(%rax)
    je .Lowned_primitive_right_ready
    movzbl 39(%rax), %ecx
    testl %ecx, %ecx
    jz .Lowned_primitive_right_sign
    subl $64, %ecx
    shlq %cl, %r10
    sarq %cl, %r10
    movq %r10, %r9
    sarq $63, %r9
.Lowned_primitive_right_sign:
    testq %r9, %r9
    jns .Lowned_primitive_right_ready
    xorl $1, %r11d
    negq %r10
    movq $0, %rax
    sbbq %r9, %rax
    movq %rax, %r9
.Lowned_primitive_right_ready:
    movq 16(%rsi), %rax
    movq (%rsi), %rdx
    movq 8(%rsi), %r8
    xorl %esi, %esi
    cmpb $0, 38(%rax)
    je .Lowned_primitive_left_ready
    movzbl 39(%rax), %ecx
    testl %ecx, %ecx
    jz .Lowned_primitive_left_sign
    subl $64, %ecx
    shlq %cl, %rdx
    sarq %cl, %rdx
    movq %rdx, %r8
    sarq $63, %r8
.Lowned_primitive_left_sign:
    testq %r8, %r8
    jns .Lowned_primitive_left_ready
    movl $1, %esi
    negq %rdx
    movq $0, %rax
    sbbq %r8, %rax
    movq %rax, %r8
.Lowned_primitive_left_ready:
    movl %r11d, %ecx
    jmp .Lowned_bounded_calculate
.Lowned_combine_bounded:
    movzbl 31(%r8), %esi
    shrl $7, %esi
    movzbl 31(%r9), %eax
    shrl $7, %eax
    xorl %eax, %ecx
    movq 8(%r8), %rax
    movq (%rax), %rdx
    cmpq $2, %r10
    jb .Lowned_bounded_left_one
    movq 8(%rax), %r8
    jmp .Lowned_bounded_right
.Lowned_bounded_left_one:
    xorl %r8d, %r8d
.Lowned_bounded_right:
    movq 8(%r9), %rax
    movq (%rax), %r10
    cmpq $2, %r11
    jb .Lowned_bounded_right_one
    movq 8(%rax), %r9
    jmp .Lowned_bounded_calculate
.Lowned_bounded_right_one:
    xorl %r9d, %r9d
.Lowned_bounded_calculate:
    cmpl %esi, %ecx
    jne .Lowned_bounded_difference
    addq %r10, %rdx
    adcq %r9, %r8
    jnc .Lowned_bounded_publish_left
    movl %esi, %r9d
    movq %rdx, %rsi
    movq %r8, %rdx
    movl $1, %ecx
    movl %r9d, %r8d
    jmp numz_owned_triple
.Lowned_bounded_difference:
    cmpq %r9, %r8
    ja .Lowned_bounded_left_larger
    jb .Lowned_bounded_right_larger
    cmpq %r10, %rdx
    jae .Lowned_bounded_left_larger
.Lowned_bounded_right_larger:
    movq %r10, %rax
    subq %rdx, %rax
    sbbq %r8, %r9
    movq %rax, %rsi
    movq %r9, %rdx
    jmp num_integer_from_u128
.Lowned_bounded_left_larger:
    subq %r10, %rdx
    sbbq %r9, %r8
.Lowned_bounded_publish_left:
    movl %esi, %ecx
    movq %rdx, %rsi
    movq %r8, %rdx
    jmp num_integer_from_u128
    .cfi_endproc
.size numz_sub_owned, .-numz_sub_owned
/* Bounded heap products have a proved wide result and disjoint final digits.
 * Publish the owner before the kernel and reuse the expired left-owner register
 * for normalisation, avoiding another dependent owner load on the return path. */
.p2align 4
.globl numz_mul_owned
.hidden numz_mul_owned
.type numz_mul_owned, @function
numz_mul_owned:
    .cfi_startproc
    endbr64
    leaq number_numz_backend(%rip), %rax
    cmpq %rax, 16(%rsi)
    jne .Lowned_product_native_left
    cmpq %rax, 16(%rdx)
    jne .Lowned_product_native_right
    movq (%rsi), %r8
    movq (%rdx), %r9
    movq 16(%r8), %rax
    leaq -2(%rax), %r10
    cmpq $17, %r10
    ja .Lowned_product_heap_short
    movq 16(%r9), %rcx
    leaq -2(%rcx), %r10
    cmpq $17, %r10
    ja numz_mul_general_owned
    /* Base products need no recursive workspace. Equal-owner squares retain fixed columns through nineteen words. */
    cmpq $16, %rax
    jb .Lowned_heap_product_scope
    cmpq $16, %rcx
    jb .Lowned_heap_product_scope
    cmpq %r9, %r8
    jne numz_mul_general_owned
.Lowned_heap_product_scope:
    movq num_scope_current@gottpoff(%rip), %r10
    cmpq $0, %fs:(%r10)
    jne numz_mul_owned_fallback
    cmpq $2, %rax
    jne .Lowned_heap_product_frame
    cmpq $2, %rcx
    jne .Lowned_heap_product_frame
    movzbl 31(%r8), %eax
    xorb 31(%r9), %al
    shrl $7, %eax
    movq 8(%r8), %r10
    movq 8(%r9), %r11
    movl %eax, %r9d
    movq (%r10), %rsi
    movq 8(%r10), %rdx
    movq (%r11), %rcx
    movq 8(%r11), %r8
    jmp .Lowned_product_pair_unscoped
.Lowned_heap_product_frame:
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
    movq %r9, %r13
    addq %rcx, %rax
    leaq 32(,%rax,8), %rdi
    call num_owned_allocate
    testq %rax, %rax
    jz .Lowned_heap_product_failed
    movq 16(%r12), %r10
    addq 16(%r13), %r10
    movq %r10, 16(%rax)
    movq $0, (%rax)
    leaq 32(%rax), %rdi
    movq %rdi, 8(%rax)
    movzbl 31(%r12), %edx
    xorb 31(%r13), %dl
    andl $128, %edx
    orl $64, %edx
    shlq $56, %rdx
    orq %r10, %rdx
    movq %rdx, 24(%rax)
    movq %rax, %xmm0
    movups %xmm0, (%rbx)
    leaq number_numz_backend(%rip), %rdx
    movq %rdx, 16(%rbx)
    cmpq %r13, %r12
    jne .Lowned_heap_product_order
    movq 16(%r12), %rdx
    cmpq $2, %rdx
    jbe .Lowned_heap_product_order
    movq 8(%r12), %rsi
    movq %rax, %r12
    cmpq $4, %rdx
    je .Lowned_heap_square_four
    call numz_words_square
    jmp .Lowned_heap_product_publish
.Lowned_heap_square_four:
    call numz_words_square_four
    jmp .Lowned_heap_product_publish
.Lowned_heap_product_order:
    movq 16(%r12), %rdx
    movq 16(%r13), %r8
    movq 8(%r12), %rsi
    movq 8(%r13), %rcx
    cmpq %r8, %rdx
    jae .Lowned_heap_product_run
    xchgq %rsi, %rcx
    xchgq %rdx, %r8
.Lowned_heap_product_run:
    movq %rax, %r12
    cmpq $4, %rdx
    jne .Lowned_heap_product_general_run
    cmpq $4, %r8
    jne .Lowned_heap_product_general_run
    movq %rcx, %rdx
    call numz_words_mul_four
    jmp .Lowned_heap_product_publish
.Lowned_heap_product_general_run:
    call numz_words_mul
.Lowned_heap_product_publish:
    cmpq $1, %rax
    sbbq $0, 16(%r12)
    jmp .Lowned_heap_product_return
.Lowned_heap_product_failed:
    pxor %xmm0, %xmm0
    movups %xmm0, (%rbx)
    movq $0, 16(%rbx)
.Lowned_heap_product_return:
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
.Lowned_product_heap_short:
    cmpq $1, %rax
    jne numz_mul_general_owned
    cmpq $1, 16(%r9)
    jne numz_mul_general_owned
    movzbl 31(%r8), %ecx
    xorb 31(%r9), %cl
    shrl $7, %ecx
    movq 8(%r8), %r8
    movq 8(%r9), %r9
    movq (%r8), %rax
    mulq (%r9)
    movq %rax, %rsi
    jmp num_integer_from_u128
/* A mixed pair needs only native magnitude decoding, not borrowed owner descriptors or repeated multiplication. */
.p2align 4
.Lowned_product_native_left:
    cmpq %rax, 16(%rdx)
    jne numz_mul_owned_fallback
    movq %rsi, %r10
    movq (%rdx), %r11
    jmp .Lowned_product_native_pair
.Lowned_product_native_right:
    movq %rdx, %r10
    movq (%rsi), %r11
.Lowned_product_native_pair:
    cmpq $2, 16(%r11)
    jne numz_mul_owned_fallback
    movq 16(%r10), %rax
    leaq number_primitive_backends+1536(%rip), %r8
    cmpq %r8, %rax
    je .Lowned_product_native_unsigned
    addq $256, %r8
    cmpq %r8, %rax
    jne numz_mul_owned_fallback
    movq (%r10), %rcx
    movq 8(%r10), %r8
    movzbl 31(%r11), %r9d
    shrl $7, %r9d
    testq %r8, %r8
    jns .Lowned_product_native_magnitude
    negq %rcx
    adcq $0, %r8
    negq %r8
    xorl $1, %r9d
    jmp .Lowned_product_native_magnitude
.Lowned_product_native_unsigned:
    movq (%r10), %rcx
    movq 8(%r10), %r8
    movzbl 31(%r11), %r9d
    shrl $7, %r9d
.Lowned_product_native_magnitude:
    testq %r8, %r8
    jz numz_mul_owned_fallback
    movq 8(%r11), %r10
    movq (%r10), %rsi
    movq 8(%r10), %rdx
    jmp numz_product_u128_owned
    .cfi_endproc
.size numz_mul_owned, .-numz_mul_owned

/* Full two-word inputs prove a wide result. Allocate its only owner and fill it directly;
 * active scopes retain the portable registration path before any allocation or mutation. */
.p2align 4
.globl numz_product_u128_owned
.hidden numz_product_u128_owned
.type numz_product_u128_owned, @function
numz_product_u128_owned:
    .cfi_startproc
    endbr64
    movq num_scope_current@gottpoff(%rip), %r10
    cmpq $0, %fs:(%r10)
    jne numz_product_u128_owned_fallback
.Lowned_product_pair_unscoped:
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
    movq %rdi, %rbx
    movq %rsi, %r12
    movq %rdx, %r13
    movq %rcx, %r14
    movq %r8, %r15
    movzbl %r9b, %eax
    /* The fresh return slot retains the sign across allocation; publication clears this word. */
    movq %rax, 8(%rbx)
    movl $64, %edi
    call num_owned_allocate
    testq %rax, %rax
    jz .Lowned_product_pair_failed
    movq %rax, %r11
    movq %r12, %rax
    mulq %r14
    movq %rax, 32(%r11)
    movq %rdx, %rcx
    movq %r12, %rax
    mulq %r15
    addq %rax, %rcx
    adcq $0, %rdx
    movq %rdx, %rsi
    xorl %r8d, %r8d
    movq %r13, %rax
    mulq %r14
    addq %rax, %rcx
    adcq %rdx, %rsi
    adcq $0, %r8
    movq %rcx, 40(%r11)
    movq %r13, %rax
    mulq %r15
    addq %rsi, %rax
    adcq %r8, %rdx
    movq %rax, 48(%r11)
    movq %rdx, 56(%r11)
    movl $4, %r8d
    cmpq $1, %rdx
    sbbq $0, %r8
    movq %r8, 16(%r11)
    movq 8(%rbx), %rax
    shlq $63, %rax
    movabsq $0x4000000000000004, %r8
    orq %rax, %r8
    movq %r8, 24(%r11)
    movq $0, (%r11)
    leaq 32(%r11), %r8
    movq %r8, 8(%r11)
    movq %r11, %xmm0
    movups %xmm0, (%rbx)
    leaq number_numz_backend(%rip), %r8
    movq %r8, 16(%rbx)
    jmp .Lowned_product_pair_return
.Lowned_product_pair_failed:
    pxor %xmm0, %xmm0
    movups %xmm0, (%rbx)
    movq $0, 16(%rbx)
.Lowned_product_pair_return:
    movq %rbx, %rax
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
    popq %rbx
    .cfi_adjust_cfa_offset -8
    .cfi_restore %rbx
    ret
    .cfi_endproc
.size numz_product_u128_owned, .-numz_product_u128_owned

/* The dispatcher supplies a live owner; cleared public handles never enter this callback.
 * The canonical signed two-bit field occupies bits 62..63 of the packed metadata. */
.p2align 4
.globl numz_sign_handle
.hidden numz_sign_handle
.type numz_sign_handle, @function
numz_sign_handle:
    .cfi_startproc
    endbr64
    movq (%rdi), %rax
    movq 24(%rax), %rax
    sarq $62, %rax
    ret
    .cfi_endproc
.size numz_sign_handle, .-numz_sign_handle
/* Clone through the ordinary owner constructor without building another by-value call frame. */
.p2align 4
.globl numz_clone_owned
.hidden numz_clone_owned
.type numz_clone_owned, @function
numz_clone_owned:
    .cfi_startproc
    endbr64
    movq 8(%rsp), %r8
    testq %r8, %r8
    jz .Lclone_missing_payload
    movzbl 31(%r8), %ecx
    shrb $7, %cl
    movq 16(%r8), %rdx
    movq 8(%r8), %rsi
    jmp numz_owned_words
.Lclone_missing_payload:
    pxor %xmm0, %xmm0
    movq %rdi, %rax
    movups %xmm0, (%rdi)
    movq $0, 16(%rdi)
    ret
    .cfi_endproc
.size numz_clone_owned, .-numz_clone_owned

/* Select the concrete sign and tail-call the common owner constructor without copying the handle. */
.p2align 4
.globl numz_with_sign_owned
.hidden numz_with_sign_owned
.type numz_with_sign_owned, @function
numz_with_sign_owned:
    .cfi_startproc
    endbr64
    movq 8(%rsp), %r8
    testl %esi, %esi
    jnz .Lwith_sign_explicit
    movq 24(%r8), %rcx
    notq %rcx
    shrq $63, %rcx
    jmp .Lwith_sign_capture
.Lwith_sign_explicit:
    cmpl $-1, %esi
    sete %cl
.Lwith_sign_capture:
    movq 16(%r8), %rdx
    movq 8(%r8), %rsi
    jmp numz_owned_words
    .cfi_endproc
.size numz_with_sign_owned, .-numz_with_sign_owned

/* A validated copy retains capacity and ownership; only insufficient storage enters C. */
.p2align 4
.globl numz_copy_values
.hidden numz_copy_values
.type numz_copy_values, @function
numz_copy_values:
    .cfi_startproc
    endbr64
    cmpq %rdi, %rsi
    je .Lcopy_values_same
    movq (%rdi), %r8
    movq (%rsi), %r9
    movq 16(%r9), %rdx
    movq 24(%r8), %rax
    shlq $3, %rax
    shrq $3, %rax
    cmpq %rdx, %rax
    jb numz_copy_values_fallback
    movzbl 31(%r9), %ecx
    andl $192, %ecx
    movzbl 31(%r8), %eax
    andl $63, %eax
    orl %ecx, %eax
    movb %al, 31(%r8)
    movq %rdx, 16(%r8)
    movq 8(%r9), %rsi
    movq 8(%r8), %rdi
    jmp numz_words_copy
.Lcopy_values_same:
    movl $1, %eax
    ret
    .cfi_endproc
.size numz_copy_values, .-numz_copy_values

/* Ordinary ownership needs neither scope removal nor arena bookkeeping. The slow branch
 * reaches the C implementation before clearing any handle or releasing any allocation. */
.p2align 4
.globl numz_destroy_owned
.hidden numz_destroy_owned
.type numz_destroy_owned, @function
numz_destroy_owned:
    .cfi_startproc
    endbr64
    testq %rdi, %rdi
    jz .Ldestroy_owned_return
    movq (%rdi), %rax
    testq %rax, %rax
    jz .Ldestroy_owned_clear
    movq num_scope_current@gottpoff(%rip), %rcx
    cmpq $0, %fs:(%rcx)
    jne numz_destroy_owned_fallback
    cmpq $0, (%rax)
    jne numz_destroy_owned_fallback
    pxor %xmm0, %xmm0
    movq $0, 16(%rdi)
    movups %xmm0, (%rdi)
    testb $32, 31(%rax)
    jnz .Ldestroy_owned_digits
    leaq 32(%rax), %rdx
    cmpq %rdx, 8(%rax)
    jne .Ldestroy_owned_plain
    movq 24(%rax), %rsi
    shlq $3, %rsi
    shrq $3, %rsi
    cmpq $125, %rsi
    ja .Ldestroy_owned_plain
    leaq 32(,%rsi,8), %rsi
    movq numz_adjacent_idle@gottpoff(%rip), %rcx
    cmpq $0, %fs:(%rcx)
    jne .Ldestroy_owned_adjacent_release
    movq numz_adjacent_bytes@gottpoff(%rip), %rdx
    movq %rsi, %fs:(%rdx)
    movq %rax, %fs:(%rcx)
    ret
.Ldestroy_owned_adjacent_release:
    movq %rax, %rdi
    jmp numz_adjacent_release
.Ldestroy_owned_plain:
    movq %rax, %rdi
.Ldestroy_owned_control:
    testb $8, %dil
    jnz .Ldestroy_owned_reusable
    jmp num_owned_release
.Ldestroy_owned_reusable:
    movq numz_control_idle@gottpoff(%rip), %rax
    cmpq $0, %fs:(%rax)
    jne numz_control_release
    movq %rdi, %fs:(%rax)
    ret
.Ldestroy_owned_digits:
    pushq %rbx
    .cfi_adjust_cfa_offset 8
    .cfi_offset %rbx, -16
    movq %rax, %rbx
    movq 8(%rax), %rdi
    call free@PLT
    movq %rbx, %rdi
    popq %rbx
    .cfi_adjust_cfa_offset -8
    .cfi_restore %rbx
    jmp .Ldestroy_owned_control
.Ldestroy_owned_clear:
    pxor %xmm0, %xmm0
    movq $0, 16(%rdi)
    movups %xmm0, (%rdi)
.Ldestroy_owned_return:
    ret
    .cfi_endproc
.size numz_destroy_owned, .-numz_destroy_owned

.section .note.GNU-stack,"",@progbits

/* Same-effective-sign wide owners retain only the descriptor across the word
 * call. Capacity failures use original operand order, preserving subtraction
 * retries even when effective signs differ from their stored signs. */
    .text
    .p2align 4
    .globl numz_add_equal_signs_values
    .hidden numz_add_equal_signs_values
    .type numz_add_equal_signs_values, @function
numz_add_equal_signs_values:
    .cfi_startproc
    endbr64
    movq 16(%rsi), %r9
    movq 16(%rdx), %r8
    movq %r9, %r10
    cmpq %r8, %r9
    cmovbq %r8, %r10
    movq %r10, %r11
    addq $1, %r11
    jc numz_add_equal_signs_values_fallback
    movl 24(%rdi), %eax
    cmpq %r11, %rax
    jb numz_add_equal_signs_values_fallback
    movzbl 31(%rdi), %r11d
    andl $63, %r11d
    shll $6, %ecx
    orl %ecx, %r11d
    movb %r11b, 31(%rdi)
    cmpq %r8, %r9
    jae .Lequal_owner_ordered
    xchgq %rsi, %rdx
    movq %r9, %r8
    movq %r10, %r9
.Lequal_owner_ordered:
    pushq %rdi
    .cfi_adjust_cfa_offset 8
    cmpq %rdx, %rsi
    je .Lequal_owner_double
    movq %r9, %rcx
    movq 8(%rdi), %rdi
    movq 8(%rsi), %rsi
    movq 8(%rdx), %rdx
    call numz_words_add_magnitude
.Lequal_owner_publish:
    popq %rdi
    .cfi_adjust_cfa_offset -8
    movq %rax, 16(%rdi)
    movl $1, %eax
    ret
.Lequal_owner_double:
    .cfi_adjust_cfa_offset 8
    movq %r9, %rdx
    movq 8(%rdi), %rdi
    movq 8(%rsi), %rsi
    call numz_words_double_magnitude
    jmp .Lequal_owner_publish
    .cfi_endproc
    .size numz_add_equal_signs_values, .-numz_add_equal_signs_values

/* Opposite effective signs branch directly on the proved magnitude order.
 * Each side proves capacity before changing the original descriptors or
 * effective right sign, retaining exact C retry semantics on every fallback. */
    .text
    .p2align 4
    .globl numz_add_different_signs_values
    .hidden numz_add_different_signs_values
    .type numz_add_different_signs_values, @function
numz_add_different_signs_values:
    .cfi_startproc
    endbr64
    movq 16(%rsi), %r8
    movq 16(%rdx), %r9
    cmpq %r9, %r8
    ja .Ldifferent_owner_left
    jb .Ldifferent_owner_right
    movq 8(%rsi), %r10
    movq 8(%rdx), %r11
    movq %r8, %rax
.Ldifferent_owner_compare:
    decq %rax
    movq (%r10,%rax,8), %r8
    cmpq (%r11,%rax,8), %r8
    jne .Ldifferent_owner_digit_order
    testq %rax, %rax
    jnz .Ldifferent_owner_compare
    movq $0, 16(%rdi)
    andb $63, 31(%rdi)
    movl $1, %eax
    ret
.Ldifferent_owner_digit_order:
    movq %r9, %r8
    ja .Ldifferent_owner_left
.Ldifferent_owner_right:
    movl 24(%rdi), %r11d
    cmpq %r9, %r11
    jb numz_add_different_signs_values_fallback
    movq %rsi, %r11
    movq %rdx, %rsi
    movq %r11, %rdx
    jmp .Ldifferent_owner_sign
.Ldifferent_owner_left:
    movl 24(%rdi), %r11d
    cmpq %r8, %r11
    jb numz_add_different_signs_values_fallback
    movq %r8, %r10
    movq %r9, %r8
    movq %r10, %r9
    /* Only the encoded low sign byte is published; no full signed expansion is needed. */
    movzbl 31(%rsi), %ecx
    sarb $6, %cl
.Ldifferent_owner_sign:
    movzbl 31(%rdi), %r11d
    andl $63, %r11d
    shll $6, %ecx
    orl %ecx, %r11d
    movb %r11b, 31(%rdi)
    movq %r9, %rcx
    pushq %rdi
    .cfi_adjust_cfa_offset 8
    movq 8(%rdi), %rdi
    movq 8(%rsi), %rsi
    movq 8(%rdx), %rdx
    call numz_words_sub_magnitude
    popq %rdi
    .cfi_adjust_cfa_offset -8
    movq %rax, 16(%rdi)
    movl $1, %eax
    ret
    .cfi_endproc
    .size numz_add_different_signs_values, .-numz_add_different_signs_values
