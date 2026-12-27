/**
 * @file numz_bits_value_x86_64.s
 * @brief Native owning logical methods sharing the existing signed and span kernels.
 *
 * Unbounded complement changes a sign-magnitude integer by one and reverses
 * its sign. Final owned storage publishes its capacity/sign metadata; the
 * existing short-operand kernels perform bounded carry propagation and tail
 * copying. Scoped and narrow results retain the complete C implementation.
 * Three-word negatives check their sole shrinking boundary in a separate leaf,
 * preserving the common wide path's instruction layout.
 * Four/eight-word complements copy fixed packets and finish a low-word change
 * directly when no carry or borrow crosses that word; the shared short kernels
 * retain complete propagation and normalisation for the remaining cases.
 * The unpublished return slot preserves the original count across allocation,
 * avoiding a repeated count/sign decode from capacity metadata.
 * Single-bit updates copy directly into one final adjacent owner after resolving
 * the negative magnitude's low-zero prefix. Updates above its first non-zero
 * word reverse the stored bit; its first word uses the exact decrement/edit/increment
 * identity. Extending, narrowing, borrowed carries and scoped updates retain the C policy.
 * Their untouched by-value argument supplies input state after allocation;
 * only the independent return slot needs a saved register.
 * Proved two-to-eight-word copies use overlapping bounded packets; larger
 * owners retain the shared general copy kernel.
 * Idempotent set/clear operations tail-call the independent clone constructor,
 * matching the portable policy without repeating the unchanged digit update.
 * Positive AND/OR/XOR select their exact result length before one final
 * allocation. Signed operations select magnitude identities and width bounds
 * from the shared C plan. Proved small results and primitive inputs use borrowed
 * stack spans; equal-magnitude identities avoid unnecessary word operations.
 * Scoped results retain the complete C ownership policy. Dense and general
 * span methods share the result contract without exposing an owner layout.
 * Positive results save their borrowed owners and operation/count
 * descriptor in the unpublished return slot across allocation. Shared span
 * kernels fill the final owner directly, without a temporary digit packet or copy.
 * Only the destination handle needs a preserved register across the allocator.
 * Released bounded adjacent storage and empty controls use the owning module's
 * per-thread allocator policy; live result allocations remain independent.
 * A proved four-word common span instead keeps all result words in preserved
 * registers, selected by a compact three-entry native operation table. It needs
 * neither a temporary result copy nor a separate borrowed-kernel call.
 * AND/XOR retain the high result digit already calculated during normalisation.
 * No layout escapes this backend, and numz.c asserts the native owner offsets.
 */
.text
.hidden num_owned_allocate
.hidden num_owned_release
.p2align 4
.globl numz_complement_value
.hidden numz_complement_value
.type numz_complement_value, @function
numz_complement_value:
    .cfi_startproc
    endbr64
    movq num_scope_current@gottpoff(%rip), %rax
    cmpq $0, %fs:(%rax)
    jne numz_complement_fallback
    movq 8(%rsp), %rax
    movq 16(%rax), %rcx
    cmpq $2, %rcx
    jbe numz_complement_fallback
    movzbl 31(%rax), %edx
    shrl $7, %edx
    testl %edx, %edx
    jz .Lcomplement_wide
    cmpq $3, %rcx
    je .Lcomplement_three
.Lcomplement_wide:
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
    movq %rcx, 8(%rbx)
    movq 8(%rax), %r12
    movq %rcx, %rdi
    xorl $1, %edx
    addq %rdx, %rdi
    movabsq $0x1ffffffffffffffb, %rax
    cmpq %rax, %rdi
    ja .Lcomplement_overflow
    leal 1(%rdx,%rdx), %edx
    shlq $62, %rdx
    movq %rdi, %r13
    orq %rdx, %r13
    cmpq $126, %rdi
    jb .Lcomplement_allocate_adjacent
    cmpq $129, %rdi
    jbe .Lcomplement_allocate_split
.Lcomplement_allocate_adjacent:
    leaq 32(,%rdi,8), %rdi
    call num_owned_allocate
    testq %rax, %rax
    jz .Lcomplement_failed
    leaq 32(%rax), %rdi
    movq %rdi, 8(%rax)
    jmp .Lcomplement_publish_owner
.Lcomplement_allocate_split:
    call numz_value_new_split
    testq %rax, %rax
    jz .Lcomplement_failed
    btsq $61, %r13
    movq 8(%rax), %rdi
.Lcomplement_publish_owner:
    movq 8(%rbx), %rcx
    movq %rax, %xmm0
    movups %xmm0, (%rbx)
    leaq number_numz_backend(%rip), %rdx
    movq %rdx, 16(%rbx)
    movq $0, (%rax)
    movq %r13, 24(%rax)
    movq %rcx, 16(%rax)
    cmpq $4, %rcx
    je .Lcomplement_packet_four
    cmpq $8, %rcx
    jne .Lcomplement_carry_span
    movdqu 32(%r12), %xmm0
    movdqu 48(%r12), %xmm1
    movups %xmm0, 32(%rdi)
    movups %xmm1, 48(%rdi)
.Lcomplement_packet_four:
    movdqu (%r12), %xmm0
    movdqu 16(%r12), %xmm1
    movups %xmm0, (%rdi)
    movups %xmm1, 16(%rdi)
    testq %r13, %r13
    jns .Lcomplement_packet_subtract
    addq $1, (%rdi)
    jc .Lcomplement_carry_span
    /* Without a low-word carry, the length published above remains exact. */
    jmp .Lcomplement_return
.Lcomplement_packet_subtract:
    subq $1, (%rdi)
    jc .Lcomplement_carry_span
    jmp .Lcomplement_return
.Lcomplement_carry_span:
    testq %r13, %r13
    movq %r12, %rsi
    leaq .Lcomplement_one(%rip), %rdx
    movl $1, %r8d
    jns .Lcomplement_subtract
    call numz_words_add_short
    jmp .Lcomplement_publish
.Lcomplement_subtract:
    call numz_words_sub_short
.Lcomplement_publish:
    movq (%rbx), %rdx
    movq %rax, 16(%rdx)
.Lcomplement_return:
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
.Lcomplement_overflow:
    call __errno_location@PLT
    movl $75, (%rax)
.Lcomplement_failed:
    pxor %xmm0, %xmm0
    movups %xmm0, (%rbx)
    movq $0, 16(%rbx)
    jmp .Lcomplement_return
    .cfi_endproc
.size numz_complement_value, .-numz_complement_value

.p2align 4
.globl numz_toggle_bit_owned
.hidden numz_toggle_bit_owned
.type numz_toggle_bit_owned, @function
numz_toggle_bit_owned:
    .cfi_startproc
    movl $2, %edx
    jmp .Lchange_bit_entry
    .cfi_endproc
.size numz_toggle_bit_owned, .-numz_toggle_bit_owned

.p2align 4
.globl numz_change_bit_owned
.hidden numz_change_bit_owned
.type numz_change_bit_owned, @function
numz_change_bit_owned:
    .cfi_startproc
    endbr64
.Lchange_bit_entry:
    movq 24(%rsp), %rax
    leaq number_numz_backend(%rip), %r8
    cmpq %r8, %rax
    jne .Lchange_bit_fallback
    movq num_scope_current@gottpoff(%rip), %rax
    cmpq $0, %fs:(%rax)
    jne .Lchange_bit_heap_fallback
    movq 8(%rsp), %r8
    movq 16(%r8), %r9
    cmpq $2, %r9
    jb .Lchange_bit_heap_fallback
    movabsq $0x1ffffffffffffffb, %rax
    cmpq %rax, %r9
    ja .Lchange_bit_heap_fallback
    movq %rsi, %r10
    shrq $6, %r10
    cmpq %r9, %r10
    jae .Lchange_bit_heap_fallback
    movq 8(%r8), %rax
    movq (%rax,%r10,8), %r11
    testb $128, 31(%r8)
    jnz .Lchange_bit_negative
    cmpq $2, %r9
    je .Lchange_bit_heap_fallback
    cmpb $2, %dl
    je .Lchange_bit_toggle
    testb %dl, %dl
    jz .Lchange_bit_clear
    btsq %rsi, %r11
    jc .Lchange_bit_clone
    jmp .Lchange_bit_width
.Lchange_bit_clear:
    btrq %rsi, %r11
    jnc .Lchange_bit_clone
    jmp .Lchange_bit_width
.Lchange_bit_toggle:
    btcq %rsi, %r11
    jmp .Lchange_bit_width
.Lchange_bit_negative:
    xorl %ecx, %ecx
    cmpq %r10, %rcx
    jae .Lchange_bit_negative_first
.Lchange_bit_negative_prefix:
    cmpq $0, (%rax,%rcx,8)
    jne .Lchange_bit_negative_above
    incq %rcx
    cmpq %r10, %rcx
    jb .Lchange_bit_negative_prefix
.Lchange_bit_negative_first:
    testq %r11, %r11
    jz .Lchange_bit_heap_fallback
    decq %r11
    movl $1, %ecx
    jmp .Lchange_bit_negative_edit
.Lchange_bit_negative_above:
    xorl %ecx, %ecx
.Lchange_bit_negative_edit:
    cmpb $2, %dl
    je .Lchange_bit_negative_toggle
    testb %dl, %dl
    jz .Lchange_bit_negative_clear
    btrq %rsi, %r11
    jnc .Lchange_bit_clone
    jmp .Lchange_bit_negative_adjust
.Lchange_bit_negative_clear:
    btsq %rsi, %r11
    jc .Lchange_bit_clone
    jmp .Lchange_bit_negative_adjust
.Lchange_bit_negative_toggle:
    btcq %rsi, %r11
.Lchange_bit_negative_adjust:
    addq %rcx, %r11
    jc .Lchange_bit_heap_fallback
    cmpq $2, %r9
    jne .Lchange_bit_width
    cmpq (%rax,%r10,8), %r11
    je .Lchange_bit_clone
    /* A two-word negative result remains heap-owned only beyond the signed native limit. */
    movq (%rax), %rcx
    movq 8(%rax), %r8
    testq %r10, %r10
    cmovzq %r11, %rcx
    cmovnzq %r11, %r8
    movabsq $0x8000000000000000, %rax
    cmpq %rax, %r8
    jb .Lchange_bit_heap_fallback
    ja .Lchange_bit_width
    testq %rcx, %rcx
    jz .Lchange_bit_heap_fallback
.Lchange_bit_width:
    leaq 1(%r10), %rax
    cmpq %r9, %rax
    jne .Lchange_bit_allocate
    testq %r11, %r11
    jz .Lchange_bit_heap_fallback
.Lchange_bit_allocate:
    pushq %rbx
    .cfi_adjust_cfa_offset 8
    .cfi_offset %rbx, -16
    movq %rdi, %rbx
    movq %r11, 8(%rbx)
    leaq (,%r10,8), %rax
    movq %rax, 16(%rbx)
    leaq 32(,%r9,8), %rdi
    call num_owned_allocate
    testq %rax, %rax
    jz .Lchange_bit_failed
    movq 16(%rsp), %rsi
    movq 16(%rsi), %rdx
    movq 24(%rsi), %rcx
    shrq $62, %rcx
    shlq $62, %rcx
    orq %rdx, %rcx
    movq 8(%rsi), %rsi
    movq $0, (%rax)
    leaq 32(%rax), %rdi
    movq %rdi, 8(%rax)
    movq %rdx, 16(%rax)
    movq %rcx, 24(%rax)
    movq %rax, (%rbx)
    cmpq $4, %rdx
    jbe .Lchange_bit_copy_head_tail
    cmpq $8, %rdx
    ja .Lchange_bit_copy_general
    movdqu 16(%rsi), %xmm0
    movdqu -32(%rsi,%rdx,8), %xmm1
    movups %xmm0, 16(%rdi)
    movups %xmm1, -32(%rdi,%rdx,8)
.Lchange_bit_copy_head_tail:
    movdqu (%rsi), %xmm0
    movdqu -16(%rsi,%rdx,8), %xmm1
    movups %xmm0, (%rdi)
    movups %xmm1, -16(%rdi,%rdx,8)
    jmp .Lchange_bit_copy_done
.Lchange_bit_copy_general:
    call numz_words_copy
.Lchange_bit_copy_done:
    movq (%rbx), %rax
    movq 16(%rbx), %rcx
    movq 8(%rbx), %rdx
    movq %rdx, 32(%rax,%rcx)
    movq $0, 8(%rbx)
    leaq number_numz_backend(%rip), %rax
    movq %rax, 16(%rbx)
.Lchange_bit_return:
    .cfi_remember_state
    movq %rbx, %rax
    popq %rbx
    .cfi_adjust_cfa_offset -8
    .cfi_restore %rbx
    ret
    .cfi_restore_state
.Lchange_bit_failed:
    pxor %xmm0, %xmm0
    movups %xmm0, (%rbx)
    movq $0, 16(%rbx)
    jmp .Lchange_bit_return
    .cfi_endproc
.size numz_change_bit_owned, .-numz_change_bit_owned

.p2align 4
.type .Lchange_bit_fallback, @function
.Lchange_bit_fallback:
    .cfi_startproc
    cmpb $2, %dl
    je numz_toggle_bit_fallback
    jmp numz_change_bit_fallback
    .cfi_endproc
.size .Lchange_bit_fallback, .-.Lchange_bit_fallback

.p2align 4
.type .Lchange_bit_heap_fallback, @function
.Lchange_bit_heap_fallback:
    .cfi_startproc
    cmpb $2, %dl
    je numz_toggle_bit_fallback
    jmp numz_change_bit_heap_owned
    .cfi_endproc
.size .Lchange_bit_heap_fallback, .-.Lchange_bit_heap_fallback

.p2align 4
.type .Lchange_bit_clone, @function
.Lchange_bit_clone:
    .cfi_startproc
    endbr64
    jmp *number_numz_backend+160(%rip)
    .cfi_endproc
.size .Lchange_bit_clone, .-.Lchange_bit_clone

.p2align 4
.globl numz_and_owned
.hidden numz_and_owned
.type numz_and_owned, @function
numz_and_owned:
    .cfi_startproc
    endbr64
    xorl %ecx, %ecx
    leaq .Lowned_bits_and_plan(%rip), %r11
    jmp .Lowned_positive_bits
    .cfi_endproc
.size numz_and_owned, .-numz_and_owned

.p2align 4
.globl numz_or_owned
.hidden numz_or_owned
.type numz_or_owned, @function
numz_or_owned:
    .cfi_startproc
    endbr64
    movl $1, %ecx
    leaq .Lowned_bits_or_plan(%rip), %r11
    jmp .Lowned_positive_bits
    .cfi_endproc
.size numz_or_owned, .-numz_or_owned

.p2align 4
.globl numz_xor_owned
.hidden numz_xor_owned
.type numz_xor_owned, @function
numz_xor_owned:
    .cfi_startproc
    endbr64
    movl $2, %ecx
    leaq .Lowned_bits_xor_plan(%rip), %r11
    jmp .Lowned_positive_bits
    .cfi_endproc
.size numz_xor_owned, .-numz_xor_owned

/* All entries preserve the original borrowed handles until the cold fallback is excluded. */
.p2align 4
.type .Lowned_positive_bits, @function
.Lowned_positive_bits:
    .cfi_startproc
    movq (%rsi), %r8
    movq (%rdx), %r9
    movzbl 31(%r8), %eax
    orb 31(%r9), %al
    testb $128, %al
    jnz .Lowned_signed_bits
    movq num_scope_current@gottpoff(%rip), %rax
    cmpq $0, %fs:(%rax)
    jne numz_bitwise_handles
    movq 16(%r8), %r10
    jmp *%r11
.Lowned_bits_and_plan:
    endbr64
    movq 16(%r9), %r11
    cmpq %r11, %r10
    cmovaq %r11, %r10
    testq %r10, %r10
    jz .Lowned_bits_equal_span
    movq 8(%r9), %r11
.Lowned_bits_and_top:
    movq 8(%r8), %rax
    movq -8(%rax,%r10,8), %rax
    andq -8(%r11,%r10,8), %rax
    jnz .Lowned_bits_equal_span
    decq %r10
    jnz .Lowned_bits_and_top
    jmp .Lowned_bits_equal_span
.Lowned_bits_or_plan:
    endbr64
    movq 16(%r9), %r11
    cmpq %r11, %r10
    jae .Lowned_bits_allocate
    xchgq %r8, %r9
    xchgq %r10, %r11
    jmp .Lowned_bits_allocate
.Lowned_bits_xor_plan:
    endbr64
    cmpq 16(%r9), %r10
    jne .Lowned_bits_or_plan
    testq %r10, %r10
    jz .Lowned_bits_equal_span
    movq 8(%r9), %r11
.Lowned_bits_xor_top:
    movq 8(%r8), %rax
    movq -8(%rax,%r10,8), %rax
    xorq -8(%r11,%r10,8), %rax
    jnz .Lowned_bits_equal_span
    decq %r10
    jnz .Lowned_bits_xor_top
.Lowned_bits_equal_span:
    /* The width scan proves both inputs may be truncated to this span. */
    movq %r10, %r11
.Lowned_bits_allocate:
    cmpq $2, %r10
    jbe numz_bitwise_handles
    jmp .Lowned_bits_packet
    .cfi_endproc
.size .Lowned_positive_bits, .-.Lowned_positive_bits

/* Store borrowed input owners and an operation/count descriptor in the
 * unpublished return slot. Shared kernels then fill the final allocation directly. */
.p2align 4
.type .Lowned_bits_packet, @function
.Lowned_bits_packet:
    .cfi_startproc
    cmpq $4, %r10
    jne .Lowned_bits_packet_frame
    cmpq $4, %r11
    je .Lowned_bits_four
.Lowned_bits_packet_frame:
    pushq %rbx
    .cfi_adjust_cfa_offset 8
    .cfi_offset %rbx, -16
    movq %rdi, %rbx
    movq %r8, (%rbx)
    movq %r9, 8(%rbx)
    shlq $62, %rcx
    orq %r10, %rcx
    movq %rcx, 16(%rbx)
    cmpq $126, %r10
    jb .Lowned_bits_packet_adjacent
    cmpq $129, %r10
    jbe .Lowned_bits_packet_split
.Lowned_bits_packet_adjacent:
    leaq 32(,%r10,8), %rdi
    movq numz_adjacent_idle@gottpoff(%rip), %rax
    movq %fs:(%rax), %rcx
    cmpq $1, %rcx
    jbe .Lowned_bits_packet_acquire
    movq numz_adjacent_bytes@gottpoff(%rip), %rdx
    cmpq %rdi, %fs:(%rdx)
    jb .Lowned_bits_packet_acquire
    movq $0, %fs:(%rax)
    movq %rcx, %rax
    jmp .Lowned_bits_packet_allocated
.Lowned_bits_packet_acquire:
    call numz_adjacent_allocate
    testq %rax, %rax
    jz .Lowned_bits_packet_failed
.Lowned_bits_packet_allocated:
    leaq 32(%rax), %rdi
    movq %rdi, 8(%rax)
    movabsq $0x4000000000000000, %rdx
    jmp .Lowned_bits_packet_restore
.Lowned_bits_packet_split:
    movl %r10d, %edi
    call numz_value_new_split
    testq %rax, %rax
    jz .Lowned_bits_packet_failed
    movq 8(%rax), %rdi
    movabsq $0x6000000000000000, %rdx
.Lowned_bits_packet_restore:
    movq (%rbx), %r8
    movq 8(%rbx), %r9
    movq 16(%rbx), %r10
    movq %r10, %rcx
    shrq $62, %rcx
    shlq $2, %r10
    shrq $2, %r10
    leaq numz_positive_bit_methods(%rip), %r11
    shlq $4, %rcx
    addq %rcx, %r11
    movq $0, (%rax)
    movq %r10, 16(%rax)
    orq %r10, %rdx
    movq %rdx, 24(%rax)
    movq %rax, %xmm0
    movups %xmm0, (%rbx)
    leaq number_numz_backend(%rip), %rdx
    movq %rdx, 16(%rbx)
    movq 8(%r8), %rsi
    movq 16(%r8), %rdx
    cmpq %r10, %rdx
    cmovaq %r10, %rdx
    movq 8(%r9), %rcx
    movq 16(%r9), %r8
    cmpq %r10, %r8
    cmovaq %r10, %r8
    cmpq %rdx, %r8
    jne .Lowned_bits_packet_general
    call *8(%r11)
    jmp .Lowned_bits_packet_return
.Lowned_bits_packet_general:
    call *(%r11)
.Lowned_bits_packet_return:
    .cfi_remember_state
    movq %rbx, %rax
    popq %rbx
    .cfi_adjust_cfa_offset -8
    .cfi_restore %rbx
    ret
    .cfi_restore_state
.Lowned_bits_packet_failed:
    pxor %xmm0, %xmm0
    movups %xmm0, (%rbx)
    movq $0, 16(%rbx)
    jmp .Lowned_bits_packet_return
    .cfi_endproc
.size .Lowned_bits_packet, .-.Lowned_bits_packet

/* A proved four-word common span fits the preserved register bank. AND and XOR
 * reuse the top digit already computed by normalisation; OR computes its top here. */
.p2align 4
.type .Lowned_bits_four, @function
.Lowned_bits_four:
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
    movq %rdi, %rbx
    movq %rax, %r15
    movq 8(%r8), %rsi
    movq 8(%r9), %rdx
    movq (%rsi), %r12
    movq 8(%rsi), %r13
    movq 16(%rsi), %r14
    leaq .Lowned_four_bit_methods(%rip), %rax
    jmp *(%rax,%rcx,8)
.Lowned_four_and:
    endbr64
    andq (%rdx), %r12
    andq 8(%rdx), %r13
    andq 16(%rdx), %r14
    jmp .Lowned_four_allocate
.Lowned_four_or:
    endbr64
    movq 24(%rsi), %r15
    orq (%rdx), %r12
    orq 8(%rdx), %r13
    orq 16(%rdx), %r14
    orq 24(%rdx), %r15
    jmp .Lowned_four_allocate
.Lowned_four_xor:
    endbr64
    xorq (%rdx), %r12
    xorq 8(%rdx), %r13
    xorq 16(%rdx), %r14
.Lowned_four_allocate:
    movl $64, %edi
    call num_owned_allocate
    testq %rax, %rax
    jz .Lowned_four_failed
    movq $0, (%rax)
    leaq 32(%rax), %rdx
    movq %rdx, 8(%rax)
    movq $4, 16(%rax)
    movabsq $0x4000000000000004, %rdx
    movq %rdx, 24(%rax)
    movq %r12, 32(%rax)
    movq %r13, 40(%rax)
    movq %r14, 48(%rax)
    movq %r15, 56(%rax)
    movq %rax, %xmm0
    movups %xmm0, (%rbx)
    leaq number_numz_backend(%rip), %rdx
    movq %rdx, 16(%rbx)
.Lowned_four_return:
    .cfi_remember_state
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
    .cfi_restore_state
.Lowned_four_failed:
    pxor %xmm0, %xmm0
    movups %xmm0, (%rbx)
    movq $0, 16(%rbx)
    jmp .Lowned_four_return
    .cfi_endproc
.size .Lowned_bits_four, .-.Lowned_bits_four

.pushsection .data.rel.ro.local,"aw",@progbits
.p2align 3
.Lowned_four_bit_methods:
    .quad .Lowned_four_and
    .quad .Lowned_four_or
    .quad .Lowned_four_xor
.popsection

/* Negative identities resolve the low-word decrement before entering an ordinary logical tail. */
.p2align 4
.type .Lowned_signed_bits, @function
.Lowned_signed_bits:
    .cfi_startproc
    movq num_scope_current@gottpoff(%rip), %rax
    cmpq $0, %fs:(%rax)
    jne numz_bitwise_signed_handles
.Lowned_signed_bits_unscoped:
    movzbl 31(%r8), %eax
    shrl $7, %eax
    movzbl 31(%r9), %r11d
    shrl $7, %r11d
.Lsigned_bits_plan:
    leal -1(%rax,%r11,2), %eax
    leal (%rcx,%rcx,2), %r11d
    addl %eax, %r11d
    leal (%r11,%r11,2), %r11d
    shll $3, %r11d
    leaq numz_dense_bit_plans(%rip), %rax
    addq %rax, %r11
    cmpb $0, 13(%r11)
    je .Lsigned_bits_width
    xchgq %r8, %r9
.Lsigned_bits_width:
    movq 16(%r8), %r10
    cmpq 16(%r9), %r10
    je .Lsigned_bits_low_words
    movzbl 14(%r11), %eax
    leaq .Lsigned_bit_widths(%rip), %r10
    movslq (%r10,%rax,4), %rax
    addq %r10, %rax
    jmp *%rax
.Lsigned_width_maximum:
    endbr64
    movq 16(%r8), %r10
    cmpq 16(%r9), %r10
    cmovbq 16(%r9), %r10
    jmp .Lsigned_width_selected
.Lsigned_width_left:
    endbr64
    movq 16(%r8), %r10
    jmp .Lsigned_width_selected
.Lsigned_width_right:
    endbr64
    movq 16(%r9), %r10
    jmp .Lsigned_width_selected
.Lsigned_width_minimum:
    endbr64
    movq 16(%r8), %r10
    cmpq 16(%r9), %r10
    cmovaq 16(%r9), %r10
.Lsigned_width_selected:
    movl $1, %esi
    cmpq 16(%r8), %r10
    ja .Lsigned_bits_ordered
    cmpq 16(%r9), %r10
    ja .Lsigned_bits_ordered
    testq %r10, %r10
    jz .Lsigned_bits_ordered
.Lsigned_bits_low_words:
    xorl %esi, %esi
    cmpb $0, 31(%r8)
    jns .Lsigned_bits_low_right
    movq 8(%r8), %rax
    cmpq $0, (%rax)
    je .Lsigned_bits_sparse
.Lsigned_bits_low_right:
    cmpb $0, 31(%r9)
    jns .Lsigned_bits_ordered
    movq 8(%r9), %rax
    cmpq $0, (%rax)
    jne .Lsigned_bits_ordered
.Lsigned_bits_sparse:
    movl $1, %esi
.Lsigned_bits_ordered:
    testl %esi, %esi
    jnz .Lsigned_bits_preallocate
    cmpq $2, %r10
    jbe .Lsigned_bits_preallocate
    movq 16(%r8), %rax
    cmpq 16(%r9), %rax
    jne .Lsigned_bits_preallocate
    movq 8(%r8), %rsi
    movq 8(%r9), %rdx
    cmpq %r8, %r9
    je .Lsigned_bits_identical
.Lsigned_bits_compare:
    movq -8(%rsi,%r10,8), %rax
    cmpq -8(%rdx,%r10,8), %rax
    jne .Lsigned_bits_compare_miss
    decq %r10
    jnz .Lsigned_bits_compare
.Lsigned_bits_identical:
    cmpb $0, 31(%r8)
    jns .Lsigned_bits_opposite
    cmpl $2, %ecx
    je .Lsigned_bits_zero
    movq 16(%r8), %rdx
    movl $1, %ecx
    jmp numz_owned_words
.Lsigned_bits_opposite:
    movq (%rsi), %rax
    movq %rax, %rsi
    negq %rsi
    andq %rax, %rsi
    xorl %edx, %edx
    testl %ecx, %ecx
    jz num_integer_from_u128
    cmpl $2, %ecx
    jne num_integer_from_u128
    addq %rsi, %rsi
    adcq $0, %rdx
    movl $1, %ecx
    jmp num_integer_from_u128
.Lsigned_bits_zero:
    xorl %esi, %esi
    xorl %edx, %edx
    xorl %ecx, %ecx
    jmp num_integer_from_u128
.Lsigned_bits_compare_miss:
    movq 16(%r8), %r10
    xorl %esi, %esi
.Lsigned_bits_preallocate:
    movzbl 12(%r11), %eax
    addq %rax, %r10
    cmpq $2, %r10
    jbe .Lsigned_bits_small
    pushq %rbx
    .cfi_adjust_cfa_offset 8
    .cfi_offset %rbx, -16
    pushq %r12
    .cfi_adjust_cfa_offset 8
    .cfi_offset %r12, -24
    subq $8, %rsp
    .cfi_adjust_cfa_offset 8
    movq %rdi, %rbx
    /* The fresh result slot is private scratch until publication, never an input owner. */
    movq %r8, (%rbx)
    movq %r9, 8(%rbx)
    movq %r10, %rdi
    shll $4, %esi
    movq (%r11,%rsi), %rax
    movq %rax, 16(%rbx)
    movslq 8(%r11), %r12
    shlq $62, %r12
    orq %rdi, %r12
    movabsq $0x1ffffffffffffffb, %rax
    cmpq %rax, %rdi
    ja .Lsigned_bits_overflow
    leaq 32(,%rdi,8), %rdi
    call num_owned_allocate
    testq %rax, %rax
    jz .Lsigned_bits_failed
    movq (%rbx), %r8
    movq 8(%rbx), %r9
    movq 16(%rbx), %r11
    movq $0, (%rax)
    leaq 32(%rax), %rdi
    movq %rdi, 8(%rax)
    movq $0, 16(%rax)
    movq %r12, 24(%rax)
    movq %rax, %xmm0
    movups %xmm0, (%rbx)
    leaq number_numz_backend(%rip), %rax
    movq %rax, 16(%rbx)
    movq 8(%r8), %rsi
    movq 16(%r8), %rdx
    movq 8(%r9), %rcx
    movq 16(%r9), %r8
    call *%r11
    movq (%rbx), %rsi
    movq %rax, 16(%rsi)
    cmpq $2, %rax
    ja .Lsigned_bits_return
    movq %rsi, %r12
    xorl %esi, %esi
    xorl %edx, %edx
    testq %rax, %rax
    jz .Lsigned_bits_native_kind
    movq 32(%r12), %rsi
    cmpq $2, %rax
    jne .Lsigned_bits_native_kind
    movq 40(%r12), %rdx
.Lsigned_bits_native_kind:
    movzbl 31(%r12), %ecx
    shrl $7, %ecx
    testl %ecx, %ecx
    jz .Lsigned_bits_native_capture
    testq %rdx, %rdx
    jns .Lsigned_bits_native_capture
    movq %rsi, %rax
    subq $1, %rax
    movq %rdx, %r8
    sbbq $0, %r8
    js .Lsigned_bits_return
.Lsigned_bits_native_capture:
    movq %rbx, %rdi
    call num_integer_from_u128
    movq %r12, %rdi
    call num_owned_release
    jmp .Lsigned_bits_return
.Lsigned_bits_return:
    .cfi_remember_state
    movq %rbx, %rax
    addq $8, %rsp
    .cfi_adjust_cfa_offset -8
    popq %r12
    .cfi_adjust_cfa_offset -8
    .cfi_restore %r12
    popq %rbx
    .cfi_adjust_cfa_offset -8
    .cfi_restore %rbx
    ret
    .cfi_restore_state
.Lsigned_bits_overflow:
    call __errno_location@PLT
    movl $75, (%rax)
.Lsigned_bits_failed:
    pxor %xmm0, %xmm0
    movups %xmm0, (%rbx)
    movq $0, 16(%rbx)
    jmp .Lsigned_bits_return
    .cfi_endproc
.size .Lowned_signed_bits, .-.Lowned_signed_bits

/* Proved two-word bounds use a borrowed result span; the common constructor owns only the final value. */
.type .Lsigned_bits_small, @function
.Lsigned_bits_small:
    .cfi_startproc
    subq $72, %rsp
    .cfi_adjust_cfa_offset 72
    movq %rdi, 24(%rsp)
    movl 8(%r11), %eax
    movl %eax, 32(%rsp)
    shll $4, %esi
    movq (%r11,%rsi), %rax
    movq 8(%r8), %rsi
    movq 16(%r8), %rdx
    movq 8(%r9), %rcx
    movq 16(%r9), %r8
    movq %rsp, %rdi
    call *%rax
    movq 24(%rsp), %rdi
    xorl %esi, %esi
    xorl %edx, %edx
    testq %rax, %rax
    jz .Lsigned_bits_small_capture
    movq (%rsp), %rsi
    cmpq $2, %rax
    jne .Lsigned_bits_small_capture
    movq 8(%rsp), %rdx
.Lsigned_bits_small_capture:
    movl 32(%rsp), %ecx
    shrl $31, %ecx
    call num_integer_from_u128
    addq $72, %rsp
    .cfi_adjust_cfa_offset -72
    ret
    .cfi_endproc
.size .Lsigned_bits_small, .-.Lsigned_bits_small

/* AND with a non-negative primitive, or OR with a negative primitive, is bounded by its low 128 bits. */
.p2align 4
.globl numz_bitwise_handles
.hidden numz_bitwise_handles
.type numz_bitwise_handles, @function
numz_bitwise_handles:
    .cfi_startproc
    endbr64
    leaq number_numz_backend(%rip), %rax
    cmpq %rax, 16(%rsi)
    je .Lbounded_mixed_left_heap
    cmpq %rax, 16(%rdx)
    jne numz_bitwise_handles_fallback
    movq (%rdx), %r8
    movq %rsi, %r9
    jmp .Lbounded_mixed_primitive
.Lbounded_mixed_left_heap:
    movq (%rsi), %r8
    movq %rdx, %r9
.Lbounded_mixed_primitive:
    movq 16(%r9), %r10
    cmpb $0, 37(%r10)
    je numz_bitwise_handles_fallback
.Lbounded_mixed_sign_probe:
    xorl %eax, %eax
    cmpb $0, 38(%r10)
    je .Lbounded_mixed_sign
    movl $127, %eax
    movzbl 39(%r10), %r11d
    subl %r11d, %eax
    btq %rax, (%r9)
    setc %al
    movzbl %al, %eax
.Lbounded_mixed_sign:
    /* The sign bit equals the AND/OR column precisely for the two bounded combinations. */
    cmpl %eax, %ecx
    jne .Lmixed_bits_borrowed
    movl %ecx, %r11d
    movq (%r9), %rsi
    movq 8(%r9), %rdx
    testl %r11d, %r11d
    jz .Lbounded_mixed_heap_words
    movzbl 39(%r10), %ecx
    cmpl $64, %ecx
    jb .Lbounded_mixed_heap_words
    subl $64, %ecx
    shlq %cl, %rsi
    sarq %cl, %rsi
    movq %rsi, %rdx
    sarq $63, %rdx
.Lbounded_mixed_heap_words:
    xorl %eax, %eax
    xorl %ecx, %ecx
    movq 16(%r8), %r9
    testq %r9, %r9
    jz .Lbounded_mixed_combine
    movq 8(%r8), %r10
    movq (%r10), %rax
    cmpq $1, %r9
    jbe .Lbounded_mixed_heap_sign
    movq 8(%r10), %rcx
.Lbounded_mixed_heap_sign:
    cmpb $0, 31(%r8)
    jns .Lbounded_mixed_combine
    negq %rax
    movq $0, %r9
    sbbq %rcx, %r9
    movq %r9, %rcx
.Lbounded_mixed_combine:
    testl %r11d, %r11d
    jnz .Lbounded_mixed_or
    andq %rax, %rsi
    andq %rcx, %rdx
    xorl %ecx, %ecx
    jmp num_integer_from_u128
.Lbounded_mixed_or:
    orq %rax, %rsi
    orq %rcx, %rdx
    negq %rsi
    movq $0, %rax
    sbbq %rdx, %rax
    movq %rax, %rdx
    movl $1, %ecx
    jmp num_integer_from_u128
    .cfi_endproc
.size numz_bitwise_handles, .-numz_bitwise_handles

/* The parent dispatcher has already validated both kinds and supplied their canonical orientation. */
.p2align 4
.globl numz_bitwise_mixed_handles
.hidden numz_bitwise_mixed_handles
.type numz_bitwise_mixed_handles, @function
numz_bitwise_mixed_handles:
    .cfi_startproc
    endbr64
    movq (%r8), %r8
    movq 16(%r9), %r10
    jmp .Lbounded_mixed_sign_probe
    .cfi_endproc
.size numz_bitwise_mixed_handles, .-numz_bitwise_mixed_handles

/* A mixed pair needs only one borrowed magnitude, without fabricating two owning handles. */
.type .Lmixed_bits_borrowed, @function
.Lmixed_bits_borrowed:
    .cfi_startproc
    movq num_scope_current@gottpoff(%rip), %r11
    cmpq $0, %fs:(%r11)
    jne numz_bitwise_handles_fallback
    cmpl $1, %ecx
    jne .Lmixed_borrowed_kind
    cmpq $2, 16(%r8)
    jbe .Lmixed_borrowed_kind
    /* The bounded sign probe already excluded negative primitives from this OR branch. */
    cmpb $0, 31(%r8)
    js .Lmixed_positive_or_negative
.Lmixed_borrowed_kind:
    cmpb $0, 31(%r8)
    js .Lmixed_borrowed_frame
    testl %eax, %eax
    jnz .Lmixed_borrowed_frame
    /* Non-canonical small positive owners retain the ordinary primitive-compaction policy. */
    cmpq $2, 16(%r8)
    jbe numz_bitwise_handles_fallback
.Lmixed_borrowed_frame:
    subq $56, %rsp
    .cfi_adjust_cfa_offset 56
    movl %ecx, 48(%rsp)
    movl %eax, 52(%rsp)
    movq (%r9), %rsi
    movq 8(%r9), %rdx
    cmpb $0, 38(%r10)
    je .Lmixed_signed_magnitude
    movzbl 39(%r10), %ecx
    cmpl $64, %ecx
    jb .Lmixed_signed_magnitude
    subl $64, %ecx
    shlq %cl, %rsi
    sarq %cl, %rsi
    movq %rsi, %rdx
    sarq $63, %rdx
.Lmixed_signed_magnitude:
    cmpl $0, 52(%rsp)
    je .Lmixed_signed_descriptor
    negq %rsi
    movq $0, %rax
    sbbq %rdx, %rax
    movq %rax, %rdx
.Lmixed_signed_descriptor:
    movq %rsi, 32(%rsp)
    movq %rdx, 40(%rsp)
    xorl %r9d, %r9d
    movl $2, %r10d
    movq %rsi, %rax
    orq %rdx, %rax
    jz .Lmixed_signed_descriptor_store
    testq %rdx, %rdx
    setnz %r9b
    incq %r9
    movl 52(%rsp), %eax
    leaq 1(,%rax,2), %r10
    shlq $62, %r10
    orq $2, %r10
.Lmixed_signed_descriptor_store:
    movq $0, (%rsp)
    leaq 32(%rsp), %rax
    movq %rax, 8(%rsp)
    movq %r9, 16(%rsp)
    movq %r10, 24(%rsp)
    movq %rsp, %r9
    movl 48(%rsp), %ecx
    movzbl 31(%r8), %eax
    orb 31(%r9), %al
    js .Lmixed_borrowed_signed
    /* The positive heap span exceeds two words, so OR/XOR cannot cancel its unmatched high word. */
    movq 16(%r8), %r10
    call .Lowned_bits_or_plan
    jmp .Lmixed_borrowed_return
.Lmixed_borrowed_signed:
    call .Lowned_signed_bits_unscoped
.Lmixed_borrowed_return:
    addq $56, %rsp
    .cfi_adjust_cfa_offset -56
    ret
    .cfi_endproc
.size .Lmixed_bits_borrowed, .-.Lmixed_bits_borrowed

/* A positive primitive OR a negative heap magnitude needs no temporary descriptor or owning handles. */
.type .Lmixed_positive_or_negative, @function
.Lmixed_positive_or_negative:
    .cfi_startproc
    pushq %rbx
    .cfi_adjust_cfa_offset 8
    .cfi_offset %rbx, -16
    movq %rdi, %rbx
    movdqu (%r9), %xmm0
    movups %xmm0, (%rdi)
    movq %r8, 16(%rdi)
    movq 16(%r8), %rdi
    movabsq $0x1ffffffffffffffb, %rax
    cmpq %rax, %rdi
    ja .Lmixed_or_overflow
    leaq 32(,%rdi,8), %rdi
    call num_owned_allocate
    testq %rax, %rax
    jz .Lmixed_or_failed
    movq 16(%rbx), %r10
    movq 8(%r10), %rcx
    movq 16(%r10), %r8
    movq $0, (%rax)
    leaq 32(%rax), %rdi
    movq %rdi, 8(%rax)
    movabsq $0xc000000000000000, %rdx
    orq %r8, %rdx
    movq %rdx, 24(%rax)
    movq %rax, 16(%rbx)
    movq %rbx, %rsi
    movl $2, %edx
    call numz_bitwise_signed_or_mixed
    movq 16(%rbx), %rsi
    movq %rax, 16(%rsi)
    cmpq $2, %rax
    jbe .Lmixed_or_compact
    movq %rsi, %xmm0
    movups %xmm0, (%rbx)
    leaq number_numz_backend(%rip), %rax
    movq %rax, 16(%rbx)
.Lmixed_or_return:
    .cfi_remember_state
    movq %rbx, %rax
    popq %rbx
    .cfi_adjust_cfa_offset -8
    .cfi_restore %rbx
    ret
    .cfi_restore_state
.Lmixed_or_compact:
    .cfi_remember_state
    movq %rbx, %rdi
    popq %rbx
    .cfi_adjust_cfa_offset -8
    .cfi_restore %rbx
    jmp numz_compact_owned
    .cfi_restore_state
.Lmixed_or_overflow:
    call __errno_location@PLT
    movl $75, (%rax)
.Lmixed_or_failed:
    pxor %xmm0, %xmm0
    movups %xmm0, (%rbx)
    movq $0, 16(%rbx)
    jmp .Lmixed_or_return
    .cfi_endproc
.size .Lmixed_positive_or_negative, .-.Lmixed_positive_or_negative

/* Only exactly -2^128 can shrink a three-word magnitude into a primitive.
 * This leaf enters before the owner's saved-register frame is established. */
.p2align 4
.type .Lcomplement_three, @function
.Lcomplement_three:
    .cfi_startproc
    movq 8(%rax), %r8
    cmpq $1, 16(%r8)
    jne .Lcomplement_wide
    movq (%r8), %r9
    orq 8(%r8), %r9
    jnz .Lcomplement_wide
    jmp numz_complement_fallback
    .cfi_endproc
.size .Lcomplement_three, .-.Lcomplement_three

.section .rodata
.p2align 2
.Lsigned_bit_widths:
    .long .Lsigned_width_maximum-.Lsigned_bit_widths
    .long .Lsigned_width_left-.Lsigned_bit_widths
    .long .Lsigned_width_right-.Lsigned_bit_widths
    .long .Lsigned_width_minimum-.Lsigned_bit_widths
.p2align 3
.Lcomplement_one:
    .quad 1
.section .note.GNU-stack,"",@progbits
