/**
 * @file number_native_x86_64.s
 * @brief Complete baseline x86-64 owning native integer arithmetic kernels.
 *
 * Binary leaves consume two borrowed homogeneous handles and write their exact
 * result into the SysV hidden return slot. Add/sub overflow preserves computed
 * bits while widening directly; heap results use the existing ownership policy.
 * Small products widen exactly, including
 * signed and unsigned full-width 64-by-64 products. No temporary handles,
 * stack buffers, optional instruction sets or generated assembly macros occur.
 * Unsigned shift slots prove native capacity from the highest set bit, then
 * tail-call the shared magnitude constructor or ordinary wide-result promotion.
 * Reversed distances and zero values preserve the portable numerical policy.
 * Unsigned complement slots increment the magnitude and reverse its sign;
 * full-width overflow shares the ordinary three-word result constructor.
 * C static assertions validate the handle and dense-row offsets.
 */
    .equ NATIVE_ROW_BYTES, 256
    .equ NATIVE_PRIMITIVE_TAG, 16
    .text

    .p2align 4
    .globl owned_mul_u128
    .hidden owned_mul_u128
    .type owned_mul_u128, @function
owned_mul_u128:
    .cfi_startproc
    endbr64
    movq 8(%rsi), %r10
    movq 8(%rdx), %r8
    testq %r10, %r10
    jz owned_mul_u128_fallback
    testq %r8, %r8
    jz owned_mul_u128_fallback
    movq (%rdx), %rcx
    movq %r10, %rdx
    movq (%rsi), %rsi
    xorl %r9d, %r9d
    jmp numz_product_u128_owned
    .cfi_endproc
    .size owned_mul_u128, .-owned_mul_u128

    .p2align 4
    .globl owned_add_u16
    .hidden owned_add_u16
    .type owned_add_u16, @function
owned_add_u16:
    .cfi_startproc
    endbr64
    movzwl (%rsi), %eax
    addw (%rdx), %ax
    jc .Lowned_add_u16_promote
    movzwl %ax, %eax
    movq %rax, (%rdi)
    movq $0, 8(%rdi)
    movq NATIVE_PRIMITIVE_TAG(%rsi), %rax
    movq %rax, NATIVE_PRIMITIVE_TAG(%rdi)
    movq %rdi, %rax
    ret
.Lowned_add_u16_promote:
    movzwl %ax, %eax
    orl $65536, %eax
    movq %rax, (%rdi)
    movq $0, 8(%rdi)
    movq NATIVE_PRIMITIVE_TAG(%rsi), %rax
    addq $2*NATIVE_ROW_BYTES, %rax
    movq %rax, NATIVE_PRIMITIVE_TAG(%rdi)
    movq %rdi, %rax
    ret
    .cfi_endproc
    .size owned_add_u16, .-owned_add_u16

    .p2align 4
    .globl owned_sub_u16
    .hidden owned_sub_u16
    .type owned_sub_u16, @function
owned_sub_u16:
    .cfi_startproc
    endbr64
    movzwl (%rsi), %eax
    subw (%rdx), %ax
    jc .Lowned_sub_u16_promote
    movzwl %ax, %eax
    movq %rax, (%rdi)
    movq $0, 8(%rdi)
    movq NATIVE_PRIMITIVE_TAG(%rsi), %rax
    movq %rax, NATIVE_PRIMITIVE_TAG(%rdi)
    movq %rdi, %rax
    ret
.Lowned_sub_u16_promote:
    movzwl %ax, %eax
    subl $65536, %eax
    movq %rax, (%rdi)
    movq $0, 8(%rdi)
    movq NATIVE_PRIMITIVE_TAG(%rsi), %rax
    addq $3*NATIVE_ROW_BYTES, %rax
    movq %rax, NATIVE_PRIMITIVE_TAG(%rdi)
    movq %rdi, %rax
    ret
    .cfi_endproc
    .size owned_sub_u16, .-owned_sub_u16

    .p2align 4
    .globl owned_mul_u16
    .hidden owned_mul_u16
    .type owned_mul_u16, @function
owned_mul_u16:
    .cfi_startproc
    endbr64
    movzwl (%rsi), %eax
    movzwl (%rdx), %ecx
    imull %ecx, %eax
    movq %rax, (%rdi)
    movq $0, 8(%rdi)
    movq NATIVE_PRIMITIVE_TAG(%rsi), %rax
    leaq 2*NATIVE_ROW_BYTES(%rax), %rax
    movq %rax, NATIVE_PRIMITIVE_TAG(%rdi)
    movq %rdi, %rax
    ret
    .cfi_endproc
    .size owned_mul_u16, .-owned_mul_u16

    .p2align 4
    .globl owned_add_i16
    .hidden owned_add_i16
    .type owned_add_i16, @function
owned_add_i16:
    .cfi_startproc
    endbr64
    movzwl (%rsi), %eax
    addw (%rdx), %ax
    jo .Lowned_add_i16_promote
    movzwl %ax, %eax
    movq %rax, (%rdi)
    movq $0, 8(%rdi)
    movq NATIVE_PRIMITIVE_TAG(%rsi), %rax
    movq %rax, NATIVE_PRIMITIVE_TAG(%rdi)
    movq %rdi, %rax
    ret
.Lowned_add_i16_promote:
    jmp .Lowned_signed16_promote
    .cfi_endproc
    .size owned_add_i16, .-owned_add_i16

    .p2align 4
    .globl owned_sub_i16
    .hidden owned_sub_i16
    .type owned_sub_i16, @function
owned_sub_i16:
    .cfi_startproc
    endbr64
    movzwl (%rsi), %eax
    subw (%rdx), %ax
    jo .Lowned_sub_i16_promote
    movzwl %ax, %eax
    movq %rax, (%rdi)
    movq $0, 8(%rdi)
    movq NATIVE_PRIMITIVE_TAG(%rsi), %rax
    movq %rax, NATIVE_PRIMITIVE_TAG(%rdi)
    movq %rdi, %rax
    ret
.Lowned_sub_i16_promote:
.Lowned_signed16_promote:
    movswl (%rsi), %ecx
    sarl $15, %ecx
    shll $16, %ecx
    movzwl %ax, %eax
    orl %ecx, %eax
    movq %rax, (%rdi)
    movq $0, 8(%rdi)
    movq NATIVE_PRIMITIVE_TAG(%rsi), %rax
    addq $2*NATIVE_ROW_BYTES, %rax
    movq %rax, NATIVE_PRIMITIVE_TAG(%rdi)
    movq %rdi, %rax
    ret
    .cfi_endproc
    .size owned_sub_i16, .-owned_sub_i16

    .p2align 4
    .globl owned_mul_i16
    .hidden owned_mul_i16
    .type owned_mul_i16, @function
owned_mul_i16:
    .cfi_startproc
    endbr64
    movswl (%rsi), %eax
    movswl (%rdx), %ecx
    imull %ecx, %eax
    movq %rax, (%rdi)
    movq $0, 8(%rdi)
    movq NATIVE_PRIMITIVE_TAG(%rsi), %rax
    leaq 2*NATIVE_ROW_BYTES(%rax), %rax
    movq %rax, NATIVE_PRIMITIVE_TAG(%rdi)
    movq %rdi, %rax
    ret
    .cfi_endproc
    .size owned_mul_i16, .-owned_mul_i16

    .p2align 4
    .globl owned_add_u32
    .hidden owned_add_u32
    .type owned_add_u32, @function
owned_add_u32:
    .cfi_startproc
    endbr64
    movl (%rsi), %eax
    addl (%rdx), %eax
    jc .Lowned_add_u32_promote
    movq %rax, (%rdi)
    movq $0, 8(%rdi)
    movq NATIVE_PRIMITIVE_TAG(%rsi), %rax
    movq %rax, NATIVE_PRIMITIVE_TAG(%rdi)
    movq %rdi, %rax
    ret
.Lowned_add_u32_promote:
    btsq $32, %rax
    movq %rax, (%rdi)
    movq $0, 8(%rdi)
    movq NATIVE_PRIMITIVE_TAG(%rsi), %rax
    addq $2*NATIVE_ROW_BYTES, %rax
    movq %rax, NATIVE_PRIMITIVE_TAG(%rdi)
    movq %rdi, %rax
    ret
    .cfi_endproc
    .size owned_add_u32, .-owned_add_u32

    .p2align 4
    .globl owned_sub_u32
    .hidden owned_sub_u32
    .type owned_sub_u32, @function
owned_sub_u32:
    .cfi_startproc
    endbr64
    movl (%rsi), %eax
    subl (%rdx), %eax
    jc .Lowned_sub_u32_promote
    movq %rax, (%rdi)
    movq $0, 8(%rdi)
    movq NATIVE_PRIMITIVE_TAG(%rsi), %rax
    movq %rax, NATIVE_PRIMITIVE_TAG(%rdi)
    movq %rdi, %rax
    ret
.Lowned_sub_u32_promote:
    movabsq $0xffffffff00000000, %rcx
    orq %rcx, %rax
    movq %rax, (%rdi)
    movq $0, 8(%rdi)
    movq NATIVE_PRIMITIVE_TAG(%rsi), %rax
    addq $3*NATIVE_ROW_BYTES, %rax
    movq %rax, NATIVE_PRIMITIVE_TAG(%rdi)
    movq %rdi, %rax
    ret
    .cfi_endproc
    .size owned_sub_u32, .-owned_sub_u32

    .p2align 4
    .globl owned_mul_u32
    .hidden owned_mul_u32
    .type owned_mul_u32, @function
owned_mul_u32:
    .cfi_startproc
    endbr64
    movl (%rsi), %eax
    movl (%rdx), %ecx
    imulq %rcx, %rax
    movq %rax, (%rdi)
    movq $0, 8(%rdi)
    movq NATIVE_PRIMITIVE_TAG(%rsi), %rax
    leaq 2*NATIVE_ROW_BYTES(%rax), %rax
    movq %rax, NATIVE_PRIMITIVE_TAG(%rdi)
    movq %rdi, %rax
    ret
    .cfi_endproc
    .size owned_mul_u32, .-owned_mul_u32

    .p2align 4
    .globl owned_add_i32
    .hidden owned_add_i32
    .type owned_add_i32, @function
owned_add_i32:
    .cfi_startproc
    endbr64
    movl (%rsi), %eax
    addl (%rdx), %eax
    jo .Lowned_add_i32_promote
    movq %rax, (%rdi)
    movq $0, 8(%rdi)
    movq NATIVE_PRIMITIVE_TAG(%rsi), %rax
    movq %rax, NATIVE_PRIMITIVE_TAG(%rdi)
    movq %rdi, %rax
    ret
.Lowned_add_i32_promote:
    jmp .Lowned_signed32_promote
    .cfi_endproc
    .size owned_add_i32, .-owned_add_i32

    .p2align 4
    .globl owned_sub_i32
    .hidden owned_sub_i32
    .type owned_sub_i32, @function
owned_sub_i32:
    .cfi_startproc
    endbr64
    movl (%rsi), %eax
    subl (%rdx), %eax
    jo .Lowned_sub_i32_promote
    movq %rax, (%rdi)
    movq $0, 8(%rdi)
    movq NATIVE_PRIMITIVE_TAG(%rsi), %rax
    movq %rax, NATIVE_PRIMITIVE_TAG(%rdi)
    movq %rdi, %rax
    ret
.Lowned_sub_i32_promote:
.Lowned_signed32_promote:
    movslq (%rsi), %rcx
    sarq $31, %rcx
    shlq $32, %rcx
    orq %rcx, %rax
    movq %rax, (%rdi)
    movq $0, 8(%rdi)
    movq NATIVE_PRIMITIVE_TAG(%rsi), %rax
    addq $2*NATIVE_ROW_BYTES, %rax
    movq %rax, NATIVE_PRIMITIVE_TAG(%rdi)
    movq %rdi, %rax
    ret
    .cfi_endproc
    .size owned_sub_i32, .-owned_sub_i32

    .p2align 4
    .globl owned_mul_i32
    .hidden owned_mul_i32
    .type owned_mul_i32, @function
owned_mul_i32:
    .cfi_startproc
    endbr64
    movslq (%rsi), %rax
    movslq (%rdx), %rcx
    imulq %rcx, %rax
    movq %rax, (%rdi)
    movq $0, 8(%rdi)
    movq NATIVE_PRIMITIVE_TAG(%rsi), %rax
    leaq 2*NATIVE_ROW_BYTES(%rax), %rax
    movq %rax, NATIVE_PRIMITIVE_TAG(%rdi)
    movq %rdi, %rax
    ret
    .cfi_endproc
    .size owned_mul_i32, .-owned_mul_i32

    .p2align 4
    .globl owned_add_u64
    .hidden owned_add_u64
    .type owned_add_u64, @function
owned_add_u64:
    .cfi_startproc
    endbr64
    movq (%rsi), %rax
    addq (%rdx), %rax
    jc .Lowned_add_u64_promote
    movq %rax, (%rdi)
    movq $0, 8(%rdi)
    movq NATIVE_PRIMITIVE_TAG(%rsi), %rax
    movq %rax, NATIVE_PRIMITIVE_TAG(%rdi)
    movq %rdi, %rax
    ret
.Lowned_add_u64_promote:
    movq %rax, (%rdi)
    movq $1, 8(%rdi)
    movq NATIVE_PRIMITIVE_TAG(%rsi), %rax
    addq $2*NATIVE_ROW_BYTES, %rax
    movq %rax, NATIVE_PRIMITIVE_TAG(%rdi)
    movq %rdi, %rax
    ret
    .cfi_endproc
    .size owned_add_u64, .-owned_add_u64

    .p2align 4
    .globl owned_sub_u64
    .hidden owned_sub_u64
    .type owned_sub_u64, @function
owned_sub_u64:
    .cfi_startproc
    endbr64
    movq (%rsi), %rax
    subq (%rdx), %rax
    jc .Lowned_sub_u64_promote
    movq %rax, (%rdi)
    movq $0, 8(%rdi)
    movq NATIVE_PRIMITIVE_TAG(%rsi), %rax
    movq %rax, NATIVE_PRIMITIVE_TAG(%rdi)
    movq %rdi, %rax
    ret
.Lowned_sub_u64_promote:
    movq %rax, (%rdi)
    movq $-1, 8(%rdi)
    movq NATIVE_PRIMITIVE_TAG(%rsi), %rax
    addq $3*NATIVE_ROW_BYTES, %rax
    movq %rax, NATIVE_PRIMITIVE_TAG(%rdi)
    movq %rdi, %rax
    ret
    .cfi_endproc
    .size owned_sub_u64, .-owned_sub_u64

    .p2align 4
    .globl owned_mul_u64
    .hidden owned_mul_u64
    .type owned_mul_u64, @function
owned_mul_u64:
    .cfi_startproc
    endbr64
    movq (%rdx), %rax
    mulq (%rsi)
    movq %rax, (%rdi)
    movq %rdx, 8(%rdi)
    movq NATIVE_PRIMITIVE_TAG(%rsi), %rax
    leaq 2*NATIVE_ROW_BYTES(%rax), %rax
    movq %rax, NATIVE_PRIMITIVE_TAG(%rdi)
    movq %rdi, %rax
    ret
    .cfi_endproc
    .size owned_mul_u64, .-owned_mul_u64

    .p2align 4
    .globl owned_add_i64
    .hidden owned_add_i64
    .type owned_add_i64, @function
owned_add_i64:
    .cfi_startproc
    endbr64
    movq (%rsi), %rax
    addq (%rdx), %rax
    jo .Lowned_add_i64_promote
    movq %rax, (%rdi)
    movq $0, 8(%rdi)
    movq NATIVE_PRIMITIVE_TAG(%rsi), %rax
    movq %rax, NATIVE_PRIMITIVE_TAG(%rdi)
    movq %rdi, %rax
    ret
.Lowned_add_i64_promote:
    jmp .Lowned_signed64_promote
    .cfi_endproc
    .size owned_add_i64, .-owned_add_i64

    .p2align 4
    .globl owned_sub_i64
    .hidden owned_sub_i64
    .type owned_sub_i64, @function
owned_sub_i64:
    .cfi_startproc
    endbr64
    movq (%rsi), %rax
    subq (%rdx), %rax
    jo .Lowned_sub_i64_promote
    movq %rax, (%rdi)
    movq $0, 8(%rdi)
    movq NATIVE_PRIMITIVE_TAG(%rsi), %rax
    movq %rax, NATIVE_PRIMITIVE_TAG(%rdi)
    movq %rdi, %rax
    ret
.Lowned_sub_i64_promote:
.Lowned_signed64_promote:
    movq %rax, (%rdi)
    movq (%rsi), %rdx
    sarq $63, %rdx
    movq %rdx, 8(%rdi)
    movq NATIVE_PRIMITIVE_TAG(%rsi), %rax
    addq $2*NATIVE_ROW_BYTES, %rax
    movq %rax, NATIVE_PRIMITIVE_TAG(%rdi)
    movq %rdi, %rax
    ret
    .cfi_endproc
    .size owned_sub_i64, .-owned_sub_i64

    .p2align 4
    .globl owned_mul_i64
    .hidden owned_mul_i64
    .type owned_mul_i64, @function
owned_mul_i64:
    .cfi_startproc
    endbr64
    movq (%rdx), %rax
    imulq (%rsi)
    movq %rax, (%rdi)
    movq %rdx, 8(%rdi)
    movq NATIVE_PRIMITIVE_TAG(%rsi), %rax
    leaq 2*NATIVE_ROW_BYTES(%rax), %rax
    movq %rax, NATIVE_PRIMITIVE_TAG(%rdi)
    movq %rdi, %rax
    ret
    .cfi_endproc
    .size owned_mul_i64, .-owned_mul_i64

    .p2align 4
    .globl owned_add_u128
    .hidden owned_add_u128
    .type owned_add_u128, @function
owned_add_u128:
    .cfi_startproc
    endbr64
    movq (%rsi), %r8
    movq 8(%rsi), %r9
    addq (%rdx), %r8
    adcq 8(%rdx), %r9
    jc .Lowned_add_u128_promote
    movq %r8, (%rdi)
    movq %r9, 8(%rdi)
    movq NATIVE_PRIMITIVE_TAG(%rsi), %rax
    movq %rax, NATIVE_PRIMITIVE_TAG(%rdi)
    movq %rdi, %rax
    ret
.Lowned_add_u128_promote:
    movq %r8, %rsi
    movq %r9, %rdx
    movl $1, %ecx
    xorl %r8d, %r8d
    jmp numz_owned_triple
    .cfi_endproc
    .size owned_add_u128, .-owned_add_u128

    .p2align 4
    .globl owned_sub_u128
    .hidden owned_sub_u128
    .type owned_sub_u128, @function
owned_sub_u128:
    .cfi_startproc
    endbr64
    movq (%rsi), %r8
    movq 8(%rsi), %r9
    subq (%rdx), %r8
    sbbq 8(%rdx), %r9
    jc .Lowned_sub_u128_promote
    movq %r8, (%rdi)
    movq %r9, 8(%rdi)
    movq NATIVE_PRIMITIVE_TAG(%rsi), %rax
    movq %rax, NATIVE_PRIMITIVE_TAG(%rdi)
    movq %rdi, %rax
    ret
.Lowned_sub_u128_promote:
    testq %r9, %r9
    jns .Lowned_sub_u128_heap
    movq %r8, (%rdi)
    movq %r9, 8(%rdi)
    movq NATIVE_PRIMITIVE_TAG(%rsi), %rax
    addq $NATIVE_ROW_BYTES, %rax
    movq %rax, NATIVE_PRIMITIVE_TAG(%rdi)
    movq %rdi, %rax
    ret
.Lowned_sub_u128_heap:
    negq %r8
    movq $0, %rdx
    sbbq %r9, %rdx
    movq %r8, %rsi
    jmp numz_owned_negative_pair
    .cfi_endproc
    .size owned_sub_u128, .-owned_sub_u128

    .p2align 4
    .globl owned_add_i128
    .hidden owned_add_i128
    .type owned_add_i128, @function
owned_add_i128:
    .cfi_startproc
    endbr64
    movq (%rsi), %r8
    movq 8(%rsi), %r9
    addq (%rdx), %r8
    adcq 8(%rdx), %r9
    jo .Lowned_add_i128_promote
    movq %r8, (%rdi)
    movq %r9, 8(%rdi)
    movq NATIVE_PRIMITIVE_TAG(%rsi), %rax
    movq %rax, NATIVE_PRIMITIVE_TAG(%rdi)
    movq %rdi, %rax
    ret
.Lowned_add_i128_promote:
    testq %r9, %r9
    js .Lowned_signed128_positive
    movq %r8, %rax
    orq %r9, %rax
    jnz .Lowned_signed128_negative
    xorl %esi, %esi
    xorl %edx, %edx
    movl $1, %ecx
    movl $1, %r8d
    jmp numz_owned_triple
    .cfi_endproc
    .size owned_add_i128, .-owned_add_i128

    .p2align 4
    .globl owned_sub_i128
    .hidden owned_sub_i128
    .type owned_sub_i128, @function
owned_sub_i128:
    .cfi_startproc
    endbr64
    movq (%rsi), %r8
    movq 8(%rsi), %r9
    subq (%rdx), %r8
    sbbq 8(%rdx), %r9
    jo .Lowned_sub_i128_promote
    movq %r8, (%rdi)
    movq %r9, 8(%rdi)
    movq NATIVE_PRIMITIVE_TAG(%rsi), %rax
    movq %rax, NATIVE_PRIMITIVE_TAG(%rdi)
    movq %rdi, %rax
    ret
.Lowned_sub_i128_promote:
    testq %r9, %r9
    js .Lowned_signed128_positive
.Lowned_signed128_negative:
    negq %r8
    movq $0, %rdx
    sbbq %r9, %rdx
    movq %r8, %rsi
    jmp numz_owned_negative_pair
.Lowned_signed128_positive:
    movq %r8, (%rdi)
    movq %r9, 8(%rdi)
    movq NATIVE_PRIMITIVE_TAG(%rsi), %rax
    subq $NATIVE_ROW_BYTES, %rax
    movq %rax, NATIVE_PRIMITIVE_TAG(%rdi)
    movq %rdi, %rax
    ret
    .cfi_endproc
    .size owned_sub_i128, .-owned_sub_i128

    .p2align 4
    .globl num_primitive_unsigned_shift_left
    .hidden num_primitive_unsigned_shift_left
    .type num_primitive_unsigned_shift_left, @function
num_primitive_unsigned_shift_left:
    .cfi_startproc
    endbr64
    movq %rsi, %rcx
    movq 8(%rsp), %r10
    movq 16(%rsp), %r11
    testq %rcx, %rcx
    jns .Lunsigned_shift_left
    negq %rcx
    jmp .Lunsigned_shift_right
    .cfi_endproc
    .size num_primitive_unsigned_shift_left, .-num_primitive_unsigned_shift_left

    .p2align 4
    .globl num_primitive_unsigned_shift_right
    .hidden num_primitive_unsigned_shift_right
    .type num_primitive_unsigned_shift_right, @function
num_primitive_unsigned_shift_right:
    .cfi_startproc
    endbr64
    movq %rsi, %rcx
    movq 8(%rsp), %r10
    movq 16(%rsp), %r11
    testq %rcx, %rcx
    jns .Lunsigned_shift_right
    negq %rcx
    jmp .Lunsigned_shift_left
    .cfi_endproc
    .size num_primitive_unsigned_shift_right, .-num_primitive_unsigned_shift_right

    /* Both entry slots retain their caller's return slot and by-value arguments unchanged. */
    .type .Lunsigned_shift_left, @function
.Lunsigned_shift_left:
    .cfi_startproc
    movq %r10, %rax
    orq %r11, %rax
    jz .Lunsigned_shift_zero
    cmpq $128, %rcx
    jae .Lunsigned_shift_promote
    testq %r11, %r11
    jz .Lunsigned_shift_low_bits
    bsrq %r11, %rax
    addq $64, %rax
    jmp .Lunsigned_shift_capacity
.Lunsigned_shift_low_bits:
    bsrq %r10, %rax
.Lunsigned_shift_capacity:
    addq %rcx, %rax
    cmpq $127, %rax
    ja .Lunsigned_shift_promote
    testb $64, %cl
    jnz .Lunsigned_shift_left_high
    movq %r10, %rsi
    movq %r11, %rdx
    shldq %cl, %rsi, %rdx
    shlq %cl, %rsi
    xorl %ecx, %ecx
    jmp num_integer_from_u128
.Lunsigned_shift_left_high:
    movq %r10, %rdx
    shlq %cl, %rdx
    xorl %esi, %esi
    xorl %ecx, %ecx
    jmp num_integer_from_u128
.Lunsigned_shift_promote:
    movq %r10, %rsi
    movq %r11, %rdx
    xorl %r8d, %r8d
    jmp numz_shift_promoted
.Lunsigned_shift_right:
    cmpq $128, %rcx
    jae .Lunsigned_shift_zero
    testb $64, %cl
    jnz .Lunsigned_shift_right_high
    movq %r10, %rsi
    movq %r11, %rdx
    shrdq %cl, %rdx, %rsi
    shrq %cl, %rdx
    xorl %ecx, %ecx
    jmp num_integer_from_u128
.Lunsigned_shift_right_high:
    movq %r11, %rsi
    shrq %cl, %rsi
    xorl %edx, %edx
    xorl %ecx, %ecx
    jmp num_integer_from_u128
.Lunsigned_shift_zero:
    xorl %esi, %esi
    xorl %edx, %edx
    xorl %ecx, %ecx
    jmp num_integer_from_u128
    .cfi_endproc
    .size .Lunsigned_shift_left, .-.Lunsigned_shift_left

    .p2align 4
    .globl num_primitive_unsigned_complement
    .hidden num_primitive_unsigned_complement
    .type num_primitive_unsigned_complement, @function
num_primitive_unsigned_complement:
    .cfi_startproc
    endbr64
    movq 8(%rsp), %rsi
    movq 16(%rsp), %rdx
    addq $1, %rsi
    jc .Lunsigned_complement_carry
    /* Without a low carry, a set upper sign bit proves the negative heap pair. */
    testq %rdx, %rdx
    js numz_owned_negative_pair
    jmp num_integer_from_negative_u128
.Lunsigned_complement_carry:
    addq $1, %rdx
    jc .Lunsigned_complement_promote
    jmp num_integer_from_negative_u128
.Lunsigned_complement_promote:
    movl $1, %ecx
    movl $1, %r8d
    jmp numz_owned_triple
    .cfi_endproc
    .size num_primitive_unsigned_complement, .-num_primitive_unsigned_complement

/* The concrete width metadata sign-extends once; the shared constructor owns any promotion. */
    .p2align 4
    .globl num_primitive_with_sign
    .hidden num_primitive_with_sign
    .type num_primitive_with_sign, @function
num_primitive_with_sign:
    .cfi_startproc
    endbr64
    movl %esi, %r9d
    movq 24(%rsp), %r10
    movq 8(%rsp), %rsi
    movq 16(%rsp), %rdx
    xorl %r8d, %r8d
    cmpb $0, 38(%r10)
    je .Lprimitive_sign_action
    movzbl 39(%r10), %ecx
    cmpl $64, %ecx
    jb .Lprimitive_sign_extended
    subl $64, %ecx
    shlq %cl, %rsi
    sarq %cl, %rsi
    movq %rsi, %rdx
    sarq $63, %rdx
.Lprimitive_sign_extended:
    testq %rdx, %rdx
    jns .Lprimitive_sign_action
    negq %rsi
    adcq $0, %rdx
    negq %rdx
    movl $1, %r8d
.Lprimitive_sign_action:
    xorl %ecx, %ecx
    testl %r9d, %r9d
    jnz .Lprimitive_sign_explicit
    xorl $1, %r8d
    movl %r8d, %ecx
    jmp num_integer_from_u128
.Lprimitive_sign_explicit:
    cmpl $-1, %r9d
    sete %cl
    jmp num_integer_from_u128
    .cfi_endproc
    .size num_primitive_with_sign, .-num_primitive_with_sign

    .section .note.GNU-stack,"",@progbits
