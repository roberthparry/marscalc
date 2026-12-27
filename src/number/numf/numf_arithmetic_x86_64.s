/*
 * @file numf_arithmetic_x86_64.s
 * @brief Baseline SysV bounded quotients, exact grid products, ratio exponents and short rounding.
 *
 * Validated proper normalised inputs use a one-word reciprocal and two quotient digits.
 * A separate word-view entry settles distinct leading quotient significands without a saved-register
 * frame; equal prefixes retain the complete remaining-word C comparison.
 * The lower approximation has deficit below 32 units. Ordinary round-to-nearest decisions
 * remain in registers; an ambiguous midpoint uses the shared exact C cross product.
 * The kernel owns no number, exponent, sign or heap allocation. All original operands are
 * retained in bounded automatic scratch only for that rare midpoint comparison.
 * The partial quotient retains its original integer arguments in caller-saved SIMD registers; these
 * exact bit moves do not execute floating arithmetic or alter its environment. A shared continuation
 * avoids a nested call for partial quotients; only an ambiguous midpoint creates stack scratch.
 * Full-width division corrects the same approximation through its exact residual and returns
 * both quotient and remainder. Its proved32-unit deficit bounds that residual to three words;
 * quotient words stay in saved registers throughout correction. Both entries share one local
 * reciprocal-and-digit routine.
 * Two-word rounding preserves exact guard/sticky and infinitesimal-tail decisions in scalar
 * registers, then lends canonical digits to the C owner's allocation/cache/lifetime policy.
 * Its checked wide scale and signed-zero rules match the independent portable implementation.
 * Complete exact intermediates enter the same rounding body with a register-zero tail, avoiding
 * a seventh stack argument and permitting their arithmetic callers to tail-call the kernel.
 * Completed quotients and roots enter a frame-free canonicalisation leaf. General precision
 * rounding also tail-dispatches there after settling its guard/sticky decision, so exponent checks
 * and canonical digit handling have one native implementation. Storage remains C-owned.
 * Single-word quotients fuse normalisation, exact hardware division and nearest-even rounding
 * without a frame or saved registers. Their non-zero word result is canonicalised directly; only
 * a genuine carry beyond64 bits enters the general pair capture. Two-word result requests keep both exact DIV instructions,
 * their intervening remainder and the complete rounding carry in registers as well. The independent
 * C implementation remains available to differential tests.
 * At exactly 64 result bits, suitable extended hardware divides both exact integer significands
 * directly. Precision, rounding and masked-exception controls are checked without modifying them;
 * every other setting keeps the integer quotient/remainder path.
 * Bounded owning roots normalise directly from the same module's private layout, guarded by C assertions.
 * The shared integer enclosure and final canonical capture settle every result; ambiguous midpoints
 * return to the complete word-root implementation. No copied C storage layout appears in a header.
 * The module-private numf_arithmetic.h declares the native and independent portable contract.
 * The shared126-fractional-bit product retains its complete middle/high carries in caller-saved
 * integer registers. Its four MUL instructions need no stack scratch, extra dispatch or CPU extension.
 * A direct short-root owner checks the concrete payload before creating its one-register frame.
 * Ordinary one-word caches enter that same kernel; radicands one and three retain their named-root path.
 * Persistent unscoped results publish their ordinary floating row directly; every other owner
 * retains the C escape/scope path. Private offsets are asserted by the owning C source.
 */
.text
.hidden numf_square_root_fallback
.hidden num_float_publish
.hidden number_numf_backend
.p2align 4
.globl num_float_square_root
.type num_float_square_root, @function
num_float_square_root:
    .cfi_startproc
    endbr64
    movq 24(%rsp), %rax
    cmpb $0, 39(%rax)
    jne .Lroot_owner_general
    movq 8(%rsp), %rax
    cmpb $0, 24(%rax)
    jne .Lroot_owner_general
    cmpb $0, 27(%rax)
    jne .Lroot_owner_general
    cmpq $2, 8(%rax)
    je .Lroot_owner_words
    cmpq $1, 8(%rax)
    jne .Lroot_owner_general
    cmpb $2, 25(%rax)
    ja .Lroot_owner_general
    cmpb $0, 25(%rax)
    je .Lroot_owner_word
    cmpq $3, 40(%rax)
    jbe .Lroot_owner_general
    jmp .Lroot_owner_ready
.Lroot_owner_word:
    cmpq $3, 32(%rax)
    jbe .Lroot_owner_general
    jmp .Lroot_owner_ready
.Lroot_owner_words:
    cmpb $0, 25(%rax)
    jne .Lroot_owner_general
.Lroot_owner_ready:
    movq (%rax), %rsi
    leaq -65(%rsi), %rdx
    cmpq $53, %rdx
    ja .Lroot_owner_general
    pushq %rbx
    .cfi_adjust_cfa_offset 8
    .cfi_offset %rbx, -16
    movq %rdi, %rbx
    movq %rax, %rdi
    call numf_sqrt_short_value
    testq %rax, %rax
    jz .Lroot_owner_invalid
    testb $0xfb, 28(%rax)
    jne .Lroot_owner_publish
    movq num_scope_current@gottpoff(%rip), %rdx
    cmpq $0, %fs:(%rdx)
    jne .Lroot_owner_publish
    leaq number_numf_backend(%rip), %rdx
    movq %rax, (%rbx)
    movq $0, 8(%rbx)
    movq %rdx, 16(%rbx)
    jmp .Lroot_owner_return
.Lroot_owner_invalid:
    pxor %xmm0, %xmm0
    movups %xmm0, (%rbx)
    movq $0, 16(%rbx)
    jmp .Lroot_owner_return
.Lroot_owner_publish:
    movq %rbx, %rdi
    movq %rax, %rsi
    call num_float_publish
.Lroot_owner_return:
    movq %rbx, %rax
    popq %rbx
    .cfi_adjust_cfa_offset -8
    .cfi_restore %rbx
    ret
.Lroot_owner_general:
    jmp numf_square_root_fallback
    .cfi_endproc
.size num_float_square_root, .-num_float_square_root

.p2align 4
.hidden numf_sqrt_short_value
.globl numf_sqrt_short_value
.type numf_sqrt_short_value, @function
numf_sqrt_short_value:
    .cfi_startproc
    endbr64
    subq $40, %rsp
    .cfi_adjust_cfa_offset 40
    movq %rdi, (%rsp)
    movq %rsi, 8(%rsp)
    movq %rdi, %r10
    movzbl 26(%r10), %ecx
    movq 16(%r10), %rax
    leaq -1(%rax,%rcx), %r9
    movq %r9, %rax
    sarq $1, %rax
    movq %rax, 16(%rsp)
    negl %ecx
    cmpb $0, 25(%r10)
    jne .Lshort_root_cached
    movq 32(%r10), %rdi
    cmpq $2, 8(%r10)
    jne .Lshort_root_word
    movq 40(%r10), %rsi
    shldq %cl, %rdi, %rsi
    shlq %cl, %rdi
    jmp .Lshort_root_normalised
.Lshort_root_cached:
    movq 40(%r10), %rdi
.Lshort_root_word:
    movq %rdi, %rsi
    shlq %cl, %rsi
    xorl %edi, %edi
.Lshort_root_normalised:
    xorl %eax, %eax
    testb $1, %r9b
    jnz .Lshort_root_prefix
    movq %rdi, %rax
    shlq $63, %rax
    shrdq $1, %rsi, %rdi
    shrq $1, %rsi
.Lshort_root_prefix:
    movq %rsi, %rdx
    movq %rdi, %rsi
    movq %rax, %rdi
    call num_integer_sqrt_quad_prefix
    movq 8(%rsp), %r9
    movl %r9d, %ecx
    movq $-1, %rdi
    shrq %cl, %rdi
    movq %rax, %rsi
    andq %rdi, %rsi
    movl $127, %ecx
    subl %r9d, %ecx
    movl $1, %r8d
    shlq %cl, %r8
    leaq -16(%r8), %r10
    cmpq %r10, %rsi
    jb .Lshort_root_round
    leaq 16(%r8), %r10
    cmpq %r10, %rsi
    jbe .Lshort_root_ambiguous
.Lshort_root_round:
    xorl %r10d, %r10d
    cmpq %r8, %rsi
    seta %r10b
    movl $128, %ecx
    subl %r9d, %ecx
    shrdq %cl, %rdx, %rax
    shrq %cl, %rdx
    addq %r10, %rax
    adcq $0, %rdx
    movq %rax, %rdi
    movq %rdx, %rsi
    movq 16(%rsp), %rdx
    subq %r9, %rdx
    incq %rdx
    movq %rdx, %rcx
    sarq $63, %rcx
    xorl %r8d, %r8d
    addq $40, %rsp
    .cfi_adjust_cfa_offset -40
    jmp numf_capture_rounded_pair
.Lshort_root_ambiguous:
    .cfi_def_cfa_offset 48
    movq (%rsp), %rdi
    movq 8(%rsp), %rsi
    addq $40, %rsp
    .cfi_adjust_cfa_offset -40
    jmp numf_sqrt_words
    .cfi_endproc
.size numf_sqrt_short_value, .-numf_sqrt_short_value

.p2align 4
.hidden numf_divide_word_wide
.globl numf_divide_word
.type numf_divide_word, @function
numf_divide_word:
    .cfi_startproc
    endbr64
    cmpq $1, %rsi
    jne .Lword_ratio_regular
    xorl %esi, %esi
    jmp numf_round_exact_pair
.Lword_ratio_regular:
    cmpq %rsi, %rdi
    je .Lword_ratio_equal
    cmpq $64, %r9
    movq %rdx, %r10
    movq %rcx, %r11
    je .Lword_ratio_extended
.Lword_ratio_integer:
    movq %rdi, %rax
    bsrq %rdi, %rdx
    bsrq %rsi, %rcx
    subl %ecx, %edx
    movl %edx, %edi
    movl %edx, %ecx
    js .Lword_ratio_negative_exponent
    movq %rsi, %rdx
    shlq %cl, %rdx
    cmpq %rdx, %rax
    setae %dl
    jmp .Lword_ratio_exponent
.Lword_ratio_negative_exponent:
    negl %ecx
    movq %rax, %rdx
    shlq %cl, %rdx
    cmpq %rsi, %rdx
    setae %dl
.Lword_ratio_exponent:
    movzbl %dl, %edx
    addl %edx, %edi
    movl %r9d, %ecx
    subl %edi, %ecx
    movslq %edi, %rdi
    movq %rdi, %rdx
    sarq $63, %rdx
    addq %rdi, %r10
    adcq %rdx, %r11
    subq %r9, %r10
    sbbq $0, %r11
    cmpq $64, %r9
    ja .Lword_ratio_two_words
    xorl %edx, %edx
    testl %ecx, %ecx
    js .Lword_ratio_shift_denominator
    cmpl $64, %ecx
    jae .Lword_ratio_shift_high
    shldq %cl, %rax, %rdx
    shlq %cl, %rax
    jmp .Lword_ratio_divide
.Lword_ratio_shift_high:
    movq %rax, %rdx
    shlq %cl, %rdx
    xorl %eax, %eax
    jmp .Lword_ratio_divide
.Lword_ratio_shift_denominator:
    negl %ecx
    shlq %cl, %rsi
.Lword_ratio_divide:
    divq %rsi
    movq %rsi, %rdi
    subq %rdx, %rdi
    cmpq %rdi, %rdx
    ja .Lword_ratio_increment
    jb .Lword_ratio_capture
    testb $1, %al
    jz .Lword_ratio_capture
.Lword_ratio_increment:
    addq $1, %rax
    jc .Lword_ratio_word_carry
.Lword_ratio_capture:
    bsfq %rax, %rcx
    shrq %cl, %rax
    addq %rcx, %r10
    adcq $0, %r11
    movq %r10, %rdx
    sarq $63, %rdx
    cmpq %rdx, %r11
    jne numf_capture_overflow
    movq %rax, %rdi
    xorl %esi, %esi
    bsrq %rax, %rdx
    incq %rdx
    movq %r10, %rcx
    jmp numf_capture_short_value
.Lword_ratio_word_carry:
    movl $1, %esi
.Lword_ratio_finish:
    movq %rax, %rdi
    movq %r10, %rdx
    movq %r11, %rcx
    jmp numf_capture_rounded_pair
.Lword_ratio_two_words:
    xorl %edi, %edi
    cmpq $64, %rcx
    jb .Lword_ratio_two_low
    cmpq $128, %rcx
    jae .Lword_ratio_two_high
    xorl %edx, %edx
    shldq %cl, %rax, %rdx
    shlq %cl, %rax
    jmp .Lword_ratio_two_divide
.Lword_ratio_two_low:
    movq %rax, %rdi
    shlq %cl, %rdi
    xorl %edx, %edx
    shldq %cl, %rax, %rdx
    movq %rdx, %rax
    xorl %edx, %edx
    jmp .Lword_ratio_two_divide
.Lword_ratio_two_high:
    movq %rax, %rdx
    shlq %cl, %rdx
    xorl %eax, %eax
.Lword_ratio_two_divide:
    divq %rsi
    movq %rax, %rcx
    movq %rdi, %rax
    divq %rsi
    movq %rsi, %rdi
    subq %rdx, %rdi
    cmpq %rdi, %rdx
    ja .Lword_ratio_two_increment
    jb .Lword_ratio_two_capture
    testb $1, %al
    jnz .Lword_ratio_two_increment
.Lword_ratio_two_capture:
    movq %rcx, %rsi
    jmp .Lword_ratio_finish
.Lword_ratio_two_increment:
    addq $1, %rax
    movq %rcx, %rsi
    adcq $0, %rsi
    jnc .Lword_ratio_finish
    movl $1, %eax
    xorl %esi, %esi
    addq $128, %r10
    adcq $0, %r11
    jmp .Lword_ratio_finish
    .cfi_endproc
.size numf_divide_word, .-numf_divide_word

/* Equal non-zero significands leave only the supplied exact binary exponent and sign. */
.Lword_ratio_equal:
    .cfi_startproc
    movl $1, %edi
    xorl %esi, %esi
    jmp numf_capture_rounded_pair
    .cfi_endproc

/* Exact non-zero 64-bit integers and their ratio are normal in the extended exponent range.
 * FILD plus unsigned correction loses no significand bit. FDIV rounds once to the exact 64-bit
 * target, and storing an extended result does not round it again. Binary scaling remains integer. */
.p2align 4
.Lword_ratio_extended:
    .cfi_startproc
    subq $32, %rsp
    .cfi_adjust_cfa_offset 32
    fnstcw (%rsp)
    movzwl (%rsp), %eax
    andl $0xf3f, %eax
    cmpl $0x33f, %eax
    jne .Lword_ratio_extended_decline
    movq %rdi, 8(%rsp)
    movq %rsi, 16(%rsp)
    fildq 8(%rsp)
    testq %rdi, %rdi
    jns .Lword_ratio_extended_denominator
    faddl .Lword_ratio_two64(%rip)
.Lword_ratio_extended_denominator:
    fildq 16(%rsp)
    testq %rsi, %rsi
    jns .Lword_ratio_extended_divide
    faddl .Lword_ratio_two64(%rip)
.Lword_ratio_extended_divide:
    fdivrp %st, %st(1)
    fstpt 8(%rsp)
    movq 8(%rsp), %rdi
    movzwl 16(%rsp), %eax
    subl $16446, %eax
    cltq
    movq %rax, %rdx
    sarq $63, %rdx
    addq %rax, %r10
    adcq %rdx, %r11
    movq %r10, %rdx
    movq %r11, %rcx
    xorl %esi, %esi
    addq $32, %rsp
    .cfi_adjust_cfa_offset -32
    jmp numf_capture_rounded_pair
.Lword_ratio_extended_decline:
    .cfi_def_cfa_offset 40
    addq $32, %rsp
    .cfi_adjust_cfa_offset -32
    jmp .Lword_ratio_integer
    .cfi_endproc

.p2align 4
.hidden numf_divide_fraction_pair
.hidden numf_divide_fraction_midpoint
.globl numf_divide_fraction_pair
.type numf_divide_fraction_pair, @function
numf_divide_fraction_pair:
    .cfi_startproc
    endbr64
    movq %rdi, %xmm0
    movq %rsi, %xmm1
    movq %rdx, %xmm2
    movq %rcx, %xmm3
    movq %r8, %xmm4
    jmp .Lfraction_lower
.Lfraction_partial_round:
    movq $-1, %rdi
    movd %xmm4, %ecx
    shrq %cl, %rdi
    andq %rax, %rdi
    movl $127, %ecx
    movd %xmm4, %r9d
    subl %r9d, %ecx
    movl $1, %r8d
    shlq %cl, %r8
    movl $128, %ecx
    subl %r9d, %ecx
    cmpl $64, %ecx
    je .Lfraction_shift_word
    shrdq %cl, %rdx, %rax
    shrq %cl, %rdx
    jmp .Lfraction_round
.Lfraction_shift_word:
    movq %rdx, %rax
    xorl %edx, %edx
.Lfraction_round:
    cmpq %r8, %rdi
    ja .Lfraction_increment
    addq $32, %rdi
    cmpq %r8, %rdi
    jb .Lfraction_done
    subq $40, %rsp
    .cfi_adjust_cfa_offset 40
    movq %rax, 8(%rsp)
    movq %rdx, 16(%rsp)
    movq %rax, %r8
    movq %rdx, %r9
    movq %xmm0, %rdi
    movq %xmm1, %rsi
    movq %xmm2, %rdx
    movq %xmm3, %rcx
    movq %xmm4, %r10
    movq %r10, (%rsp)
    call numf_divide_fraction_midpoint
    movl %eax, %r11d
    movq 8(%rsp), %rax
    movq 16(%rsp), %rdx
    addq $40, %rsp
    .cfi_adjust_cfa_offset -40
    testb %r11b, %r11b
    jz .Lfraction_done
.Lfraction_increment:
    addq $1, %rax
    adcq $0, %rdx
.Lfraction_done:
    ret
    .cfi_endproc
.size numf_divide_fraction_pair, .-numf_divide_fraction_pair

/* Internal leaf ABI: inputs RDI:RSI and RDX:RCX; outputs RDX:RAX and reciprocal RDI.
 * XMM4 holds zero for the full-width caller, or the partial precision for its shared continuation.
 * Only ordinary SysV caller-saved registers change; no intermediate numerical owner is constructed. */
.p2align 4
.type .Lfraction_lower, @function
.Lfraction_lower:
    .cfi_startproc
    movq %rcx, %r8
    movq %rdx, %r9
    movq %rdi, %r10
    movq %rsi, %r11
    xorl %edi, %edi
    cmpq $-1, %r8
    je .Lfraction_first
    leaq 1(%r8), %rdi
    movq %rdi, %rdx
    notq %rdx
    movq $-1, %rax
    divq %rdi
    movq %rax, %rdi
.Lfraction_first:
    movq %rdi, %rax
    mulq %r11
    leaq (%rdx,%r11), %rcx
    movq %rcx, %rax
    mulq %r9
    movq %rax, %r9
    movq %rdx, %rsi
    movq %rcx, %rax
    mulq %r8
    addq %rsi, %rax
    adcq $0, %rdx
    subq %rax, %r10
    sbbq %rdx, %r11
    cmpq $1, %r9
    cmc
    sbbq $0, %r10
    sbbq $0, %r11
    movq %r10, %rax
    mulq %rdi
    movq %rdx, %rsi
    movq %r11, %rax
    mulq %rdi
    addq %r10, %rax
    adcq %r11, %rdx
    addq %rsi, %rax
    adcq %rcx, %rdx
    movd %xmm4, %ecx
    testl %ecx, %ecx
    jnz .Lfraction_partial_round
    ret
    .cfi_endproc
.size .Lfraction_lower, .-.Lfraction_lower

.p2align 4
.hidden numf_divide_fraction_full
.globl numf_divide_fraction_full
.type numf_divide_fraction_full, @function
numf_divide_fraction_full:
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
    subq $24, %rsp
    .cfi_adjust_cfa_offset 24
    movq %r8, %r13
    movq %rdi, %r14
    movq %rdx, %rbp
    movq %rcx, 16(%rsp)
    pxor %xmm4, %xmm4
    call .Lfraction_lower
    movq %rdi, %rbx
    movq 16(%rsp), %r12
    xorl %r8d, %r8d
    xorl %r9d, %r9d
    movq %r14, %r10
    movq %rax, %r15
    movq %rdx, %r14
    /* The lower quotient is short by less than32 units, so R<32*D<B^3.
     * Compute its three significant words directly; the fourth is proved zero. */
    mulq %rbp
    subq %rax, %r8
    sbbq %rdx, %r9
    sbbq $0, %r10
    movq %r15, %rax
    mulq %r12
    subq %rax, %r9
    sbbq %rdx, %r10
    movq %r14, %rax
    mulq %rbp
    subq %rax, %r9
    sbbq %rdx, %r10
    movq %r14, %rax
    imulq %r12, %rax
    subq %rax, %r10
    movq %r9, %rax
    mulq %rbx
    movq %rdx, %r11
    movq %r10, %rax
    mulq %rbx
    addq %r9, %rax
    adcq $0, %rdx
    addq %r11, %rax
    adcq $0, %rdx
    leaq (%rdx,%r10), %rdi
    movq %rdi, %rax
    mulq %rbp
    subq %rax, %r8
    sbbq %rdx, %r9
    sbbq $0, %r10
    movq %rdi, %rax
    mulq %r12
    subq %rax, %r9
    sbbq %rdx, %r10
    addq %rdi, %r15
    adcq $0, %r14
    testq %r10, %r10
    jnz .Lfraction_full_correct
    cmpq %r12, %r9
    ja .Lfraction_full_correct
    jb .Lfraction_full_done
    cmpq %rbp, %r8
    jb .Lfraction_full_done
.Lfraction_full_correct:
    subq %rbp, %r8
    sbbq %r12, %r9
    addq $1, %r15
    adcq $0, %r14
.Lfraction_full_done:
    movq %r8, (%r13)
    movq %r9, 8(%r13)
    movq %r15, %rax
    movq %r14, %rdx
    addq $24, %rsp
    .cfi_adjust_cfa_offset -24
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
.size numf_divide_fraction_full, .-numf_divide_fraction_full
/* Canonical short rounding remains in scalar registers until the sole owner capture. The input scale
 * has two signed words; adding every removed bit precedes its exact signed-word range comparison.
 * Guard/sticky tests use original digits, and a rounding carry stays in the full two-word magnitude. */
.p2align 4
.hidden numf_capture_short_value
.hidden numf_capture_overflow
.globl numf_round_pair
.type numf_round_pair, @function
numf_round_pair:
    .cfi_startproc
    endbr64
    movl 8(%rsp), %eax
    jmp .Lround_pair_begin
    .cfi_endproc
.size numf_round_pair, .-numf_round_pair

.p2align 4
.globl numf_round_exact_pair
.type numf_round_exact_pair, @function
numf_round_exact_pair:
    .cfi_startproc
    endbr64
    xorl %eax, %eax
.Lround_pair_begin:
    pushq %rbx
    .cfi_adjust_cfa_offset 8
    .cfi_offset %rbx, -16
    pushq %rbp
    .cfi_adjust_cfa_offset 8
    .cfi_offset %rbp, -24
    movl %eax, %ebp
    movq %rdi, %rax
    orq %rsi, %rax
    jz .Lround_pair_zero
    movq %rdx, %r10
    movq %rcx, %r11
    testq %rsi, %rsi
    jz .Lround_pair_word_bits
    bsrq %rsi, %rbx
    addq $65, %rbx
    jmp .Lround_pair_drop
.Lround_pair_word_bits:
    bsrq %rdi, %rbx
    incq %rbx
.Lround_pair_drop:
    subq %r9, %rbx
    ja .Lround_pair_dropped
    xorl %ebx, %ebx
    jmp .Lround_pair_canonical
.Lround_pair_dropped:
    cmpq $64, %rbx
    ja .Lround_pair_high_guard
    leaq -1(%rbx), %rcx
    btq %rcx, %rdi
    jnc .Lround_pair_no_increment
    movq $-1, %rdx
    shlq %cl, %rdx
    notq %rdx
    testq %rdi, %rdx
    jnz .Lround_pair_increment
    testl %ebp, %ebp
    jnz .Lround_pair_signed_tail
    cmpq $64, %rbx
    je .Lround_pair_high_odd
    btq %rbx, %rdi
    setc %bpl
    jmp .Lround_pair_shift
.Lround_pair_high_odd:
    movl %esi, %ebp
    andl $1, %ebp
    jmp .Lround_pair_shift
.Lround_pair_high_guard:
    leaq -65(%rbx), %rcx
    btq %rcx, %rsi
    jnc .Lround_pair_no_increment
    testq %rdi, %rdi
    jnz .Lround_pair_increment
    movq $-1, %rdx
    shlq %cl, %rdx
    notq %rdx
    testq %rsi, %rdx
    jnz .Lround_pair_increment
    testl %ebp, %ebp
    jnz .Lround_pair_signed_tail
    leaq -64(%rbx), %rcx
    btq %rcx, %rsi
    setc %bpl
    jmp .Lround_pair_shift
.Lround_pair_signed_tail:
    setg %bpl
    movzbl %bpl, %ebp
    jmp .Lround_pair_shift
.Lround_pair_increment:
    movl $1, %ebp
    jmp .Lround_pair_shift
.Lround_pair_no_increment:
    xorl %ebp, %ebp
.Lround_pair_shift:
    movl %ebx, %ecx
    cmpq $64, %rbx
    jae .Lround_pair_shift_high
    shrdq %cl, %rsi, %rdi
    shrq %cl, %rsi
    jmp .Lround_pair_apply
.Lround_pair_shift_high:
    movq %rsi, %rdi
    shrq %cl, %rdi
    xorl %esi, %esi
.Lround_pair_apply:
    addq %rbp, %rdi
    adcq $0, %rsi
.Lround_pair_canonical:
    addq %rbx, %r10
    adcq $0, %r11
    movq %r10, %rdx
    movq %r11, %rcx
    popq %rbp
    .cfi_restore %rbp
    .cfi_adjust_cfa_offset -8
    popq %rbx
    .cfi_restore %rbx
    .cfi_adjust_cfa_offset -8
    jmp numf_capture_rounded_pair
    .cfi_endproc
.size numf_round_exact_pair, .-numf_round_exact_pair

/* Zero's canonical scale is independent of the incoming temporary exponent. */
.Lround_pair_zero:
    .cfi_startproc
    .cfi_def_cfa_offset 24
    .cfi_offset %rbx, -16
    .cfi_offset %rbp, -24
    xorl %edx, %edx
    xorl %ecx, %ecx
    popq %rbp
    .cfi_restore %rbp
    .cfi_adjust_cfa_offset -8
    popq %rbx
    .cfi_restore %rbx
    .cfi_adjust_cfa_offset -8
    jmp numf_capture_short_value
    .cfi_endproc

/* Already-rounded digits need no callee saves or scratch: source words, checked wide scale, sign
 * and precision all fit in the ordinary caller-saved registers until C captures the sole owner. */
.p2align 4
.globl numf_capture_rounded_pair
.type numf_capture_rounded_pair, @function
numf_capture_rounded_pair:
    .cfi_startproc
    endbr64
    movq %rdi, %rax
    orq %rsi, %rax
    jz .Lcapture_pair_zero
    movq %rdx, %r11
    movq %rcx, %r10
    testq %rdi, %rdi
    jz .Lcapture_pair_high_trailing
    bsfq %rdi, %rcx
    addq %rcx, %r11
    adcq $0, %r10
    shrdq %cl, %rsi, %rdi
    shrq %cl, %rsi
    jmp .Lcapture_pair_scale
.Lcapture_pair_high_trailing:
    bsfq %rsi, %rcx
    leaq 64(%rcx), %rax
    addq %rax, %r11
    adcq $0, %r10
    movq %rsi, %rdi
    shrq %cl, %rdi
    xorl %esi, %esi
.Lcapture_pair_scale:
    movq %r11, %rax
    sarq $63, %rax
    cmpq %rax, %r10
    jne numf_capture_overflow
    testq %rsi, %rsi
    jz .Lcapture_pair_result_word
    bsrq %rsi, %rdx
    addq $65, %rdx
    jmp .Lcapture_pair_result
.Lcapture_pair_result_word:
    bsrq %rdi, %rdx
    incq %rdx
.Lcapture_pair_result:
    movq %r11, %rcx
    jmp numf_capture_short_value
.Lcapture_pair_zero:
    xorl %edx, %edx
    xorl %ecx, %ecx
    jmp numf_capture_short_value
    .cfi_endproc
.size numf_capture_rounded_pair, .-numf_capture_rounded_pair
/* Distinct normalised leading words decide a quotient's binary exponent with caller-saved registers
 * only. Equal leading words tail-dispatch to the complete remaining-word comparison in C. The views
 * stay immutable; no arithmetic owner, stack frame, optional instruction set or floating state is used. */
.p2align 4
.globl numf_word_ratio_exponent
.hidden numf_word_ratio_exponent
.hidden numf_word_ratio_tail
.type numf_word_ratio_exponent, @function
numf_word_ratio_exponent:
    .cfi_startproc
    endbr64
    movq 8(%rdi), %r8
    movq 8(%rsi), %r9
    movq (%rdi), %rcx
    movq -8(%rcx,%r8,8), %rdx
    movq (%rsi), %rcx
    movq -8(%rcx,%r9,8), %rax
    bsrq %rdx, %r10
    bsrq %rax, %r11
    subq %r9, %r8
    shlq $6, %r8
    addq %r10, %r8
    subq %r11, %r8
    xorl $63, %r10d
    xorl $63, %r11d
    movl %r10d, %ecx
    shlq %cl, %rdx
    testl %r10d, %r10d
    jz .Lratio_right
    movq 8(%rdi), %rcx
    cmpq $1, %rcx
    je .Lratio_right
    movq (%rdi), %r9
    movq -16(%r9,%rcx,8), %r9
    movl %r10d, %ecx
    negl %ecx
    shrq %cl, %r9
    orq %r9, %rdx
.Lratio_right:
    movl %r11d, %ecx
    shlq %cl, %rax
    testl %r11d, %r11d
    jz .Lratio_compare
    movq 8(%rsi), %rcx
    cmpq $1, %rcx
    je .Lratio_compare
    movq (%rsi), %r9
    movq -16(%r9,%rcx,8), %r9
    movl %r11d, %ecx
    negl %ecx
    shrq %cl, %r9
    orq %r9, %rax
.Lratio_compare:
    cmpq %rdx, %rax
    je .Lratio_equal_prefix
    movq %r8, %rax
    adcq $0, %rax
    ret
.Lratio_equal_prefix:
    movl %r10d, %edx
    movl %r11d, %ecx
    jmp numf_word_ratio_tail
    .cfi_endproc
.size numf_word_ratio_exponent, .-numf_word_ratio_exponent

.p2align 4
.hidden numf_grid_product_126
.globl numf_grid_product_126
.type numf_grid_product_126, @function
numf_grid_product_126:
    .cfi_startproc
    endbr64
    movq %rdx, %r8
    movq %rdi, %rax
    mulq %r8
    movq %rdx, %r9
    movq %rdi, %rax
    mulq %rcx
    addq %rax, %r9
    adcq $0, %rdx
    movq %rdx, %r10
    movq %rsi, %rax
    mulq %r8
    addq %rax, %r9
    adcq $0, %rdx
    movq %rdx, %r11
    movq %rsi, %rax
    mulq %rcx
    addq %r10, %rax
    adcq $0, %rdx
    addq %r11, %rax
    adcq $0, %rdx
    shldq $2, %rax, %rdx
    shldq $2, %r9, %rax
    ret
    .cfi_endproc
.size numf_grid_product_126, .-numf_grid_product_126

.section .rodata
.p2align 3
.Lword_ratio_two64:
    .quad 0x43f0000000000000
.section .note.GNU-stack,"",@progbits
