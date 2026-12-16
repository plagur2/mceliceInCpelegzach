/*
 * Standalone x86-64 GNU assembly routines for the McEliece cryptosystem.
 * Supports both System V AMD64 ABI (Linux) and Microsoft x64 ABI (Windows MinGW-w64).
 */

#if defined(__x86_64__) || defined(_M_X64)

#if defined(_WIN32) || defined(__CYGWIN__)
  #define ARG1  %rcx
  #define ARG1D %ecx
  #define ARG2  %rdx
  #define ARG2D %edx
  #define ARG3  %r8
  #define ARG3D %r8d
  #define ARG4  %r9
  #define ARG4D %r9d
#else
  #define ARG1  %rdi
  #define ARG1D %edi
  #define ARG2  %rsi
  #define ARG2D %esi
  #define ARG3  %rdx
  #define ARG3D %edx
  #define ARG4  %rcx
  #define ARG4D %ecx
#endif

.text

/* -------------------------------------------------------------------------
 * void swapRowsAsm(int *rowA, int *rowB, int len)
 * Swaps len 32-bit integers between rowA and rowB.
 * ------------------------------------------------------------------------- */
.globl swapRowsAsm
swapRowsAsm:
    movslq ARG3D, %r10            /* r10 = (long)len */
    testq  %r10, %r10
    jle    .Lswap_done
    xorq   %r11, %r11             /* i = 0 */
.Lswap_loop:
    movl   (ARG1, %r11, 4), %eax
    movl   (ARG2, %r11, 4), %r9d
    movl   %r9d, (ARG1, %r11, 4)
    movl   %eax, (ARG2, %r11, 4)
    incq   %r11
    cmpq   %r10, %r11
    jl     .Lswap_loop
.Lswap_done:
    ret

/* -------------------------------------------------------------------------
 * void byteToBitsAsm(unsigned char byte, int *out8)
 * Unpacks one byte (LSB first) into 8 32-bit ints at out8[0..7].
 * ------------------------------------------------------------------------- */
.globl byteToBitsAsm
byteToBitsAsm:
    movl   ARG1D, %r11d           /* r11d = byte */
    xorq   %r10, %r10             /* i = 0 */
.Lb2b_loop:
    movl   %r11d, %eax
    andl   $1, %eax
    movl   %eax, (ARG2, %r10, 4)
    shrl   $1, %r11d
    incq   %r10
    cmpq   $8, %r10
    jl     .Lb2b_loop
    ret

/* -------------------------------------------------------------------------
 * unsigned char bitsToByteAsm(const int *in8)
 * Packs 8 bit-ints (LSB first) at in8[0..7] into one unsigned char.
 * ------------------------------------------------------------------------- */
.globl bitsToByteAsm
bitsToByteAsm:
    xorl   %eax, %eax             /* byte = 0 */
    movq   $7, %r10               /* i = 7 down to 0 */
.Lbits_loop:
    shll   $1, %eax
    movl   (ARG1, %r10, 4), %r11d
    andl   $1, %r11d
    orl    %r11d, %eax
    decq   %r10
    jns    .Lbits_loop
    ret

/* -------------------------------------------------------------------------
 * int arraysEqualAsm(const int *a, const int *b, int len)
 * Returns 1 if a[0..len-1] == b[0..len-1], else 0.
 * ------------------------------------------------------------------------- */
.globl arraysEqualAsm
arraysEqualAsm:
    movl   $1, %eax
    movslq ARG3D, %r10            /* r10 = (long)len */
    testq  %r10, %r10
    jle    .Leq_done
    xorq   %r11, %r11             /* i = 0 */
.Leq_loop:
    movl   (ARG1, %r11, 4), %r9d
    cmpl   (ARG2, %r11, 4), %r9d
    je     .Leq_next
    xorl   %eax, %eax
    ret
.Leq_next:
    incq   %r11
    cmpq   %r10, %r11
    jl     .Leq_loop
.Leq_done:
    ret

/* -------------------------------------------------------------------------
 * int allZerosAsm(const int *d, int size)
 * Returns 1 if every element of d[0..size-1] is 0, else 0.
 * ------------------------------------------------------------------------- */
.globl allZerosAsm
allZerosAsm:
    movl   $1, %eax
    movslq ARG2D, %r10            /* r10 = (long)size */
    testq  %r10, %r10
    jle    .Laz_done
    xorq   %r11, %r11             /* i = 0 */
.Laz_loop:
    cmpl   $0, (ARG1, %r11, 4)
    je     .Laz_next
    xorl   %eax, %eax
    ret
.Laz_next:
    incq   %r11
    cmpq   %r10, %r11
    jl     .Laz_loop
.Laz_done:
    ret

/* -------------------------------------------------------------------------
 * void bitFlipAsm(int *C, int size, int n)
 * Flips 1-based bit n in C[0..size-1] if 1 <= n <= size.
 * ------------------------------------------------------------------------- */
.globl bitFlipAsm
bitFlipAsm:
    movslq ARG2D, %r10            /* r10 = size */
    movslq ARG3D, %r11            /* r11 = n */
    cmpq   $1, %r11
    jl     .Lbf_done
    cmpq   %r10, %r11
    jg     .Lbf_done
    xorl   $1, -4(ARG1, %r11, 4)
.Lbf_done:
    ret

/* -------------------------------------------------------------------------
 * void modTwoMatrixAsm(int *matrix, int total)
 * Reduces total consecutive 32-bit integers modulo 2 via bitwise AND 1.
 * ------------------------------------------------------------------------- */
.globl modTwoMatrixAsm
modTwoMatrixAsm:
    movslq ARG2D, %r10            /* r10 = total */
    testq  %r10, %r10
    jle    .Lmod2_done
    xorq   %r11, %r11             /* i = 0 */
.Lmod2_loop:
    andl   $1, (ARG1, %r11, 4)
    incq   %r11
    cmpq   %r10, %r11
    jl     .Lmod2_loop
.Lmod2_done:
    ret

/* -------------------------------------------------------------------------
 * int syndromeLookupAsm(const int *H, const int *d)
 * Matches 4-bit syndrome vector d[0..3] against columns 0..7 of H (4x8).
 * Returns 1-based bit index (1..8) on match, or 0 if zero / not found.
 * ------------------------------------------------------------------------- */
.globl syndromeLookupAsm
syndromeLookupAsm:
    movl   0(ARG2),  %r8d
    movl   4(ARG2),  %r9d
    movl   8(ARG2),  %r10d
    movl   12(ARG2), %r11d
    movl   %r8d, %eax
    orl    %r9d, %eax
    orl    %r10d, %eax
    orl    %r11d, %eax
    jz     .Lsyn_done             /* zero syndrome -> eax is already 0 */

    xorq   ARG2, ARG2             /* reuse caller-saved ARG2 as col = 0 */
.Lsyn_col_loop:
    cmpl   %r8d,  0(ARG1, ARG2, 4)
    jne    .Lsyn_col_next
    cmpl   %r9d,  32(ARG1, ARG2, 4)
    jne    .Lsyn_col_next
    cmpl   %r10d, 64(ARG1, ARG2, 4)
    jne    .Lsyn_col_next
    cmpl   %r11d, 96(ARG1, ARG2, 4)
    jne    .Lsyn_col_next
    leal   1(ARG2), %eax          /* matched column -> return col + 1 */
    ret
.Lsyn_col_next:
    incq   ARG2
    cmpq   $8, ARG2
    jl     .Lsyn_col_loop
    xorl   %eax, %eax             /* not found -> return 0 */
.Lsyn_done:
    ret

/* -------------------------------------------------------------------------
 * int gf2ReduceAsm(int *aug, int n)
 * Performs Gauss-Jordan elimination over GF(2) on an n x (2*n) augmented
 * matrix [mat | I_n]. Returns 1 if invertible, 0 if singular.
 * ------------------------------------------------------------------------- */
.globl gf2ReduceAsm
gf2ReduceAsm:
    pushq  %rbx
    pushq  %r12
    pushq  %r13
    pushq  %r14
    pushq  %r15

    movq   ARG1, %r12             /* r12 = aug */
    movslq ARG2D, %r13            /* r13 = n */
    leaq   (%r13, %r13), %r14     /* r14 = cols = 2 * n */
    leaq   0(, %r14, 4), %r15     /* r15 = stride = cols * 4 bytes */

    xorq   %r8, %r8               /* col = 0 */
    movq   %r12, %r9              /* col_row_ptr = &aug[0][0] */
.Lgf2_col_loop:
    cmpq   %r13, %r8
    jge    .Lgf2_invertible

    /* Search for pivot row >= col with aug[row][col] == 1 */
    movq   %r8, %r10              /* row = col */
    movq   %r9, %r11              /* row_ptr = &aug[col][0] */
.Lgf2_pivot_loop:
    cmpq   %r13, %r10
    jge    .Lgf2_singular
    cmpl   $1, (%r11, %r8, 4)
    je     .Lgf2_pivot_found
    addq   %r15, %r11
    incq   %r10
    jmp    .Lgf2_pivot_loop

.Lgf2_pivot_found:
    /* Swap pivot row (r11) with current row (r9) if pivot != col */
    cmpq   %r8, %r10
    je     .Lgf2_elim_start
    xorq   %rbx, %rbx             /* j = 0 */
.Lgf2_swap_loop:
    cmpq   %r14, %rbx
    jge    .Lgf2_elim_start
    movl   (%r9,  %rbx, 4), %eax
    movl   (%r11, %rbx, 4), %edx
    movl   %edx, (%r9,  %rbx, 4)
    movl   %eax, (%r11, %rbx, 4)
    incq   %rbx
    jmp    .Lgf2_swap_loop

.Lgf2_elim_start:
    /* Eliminate all other rows with a 1 in column col via GF(2) XOR */
    xorq   %r10, %r10             /* row = 0 */
    movq   %r12, %r11             /* row_ptr = &aug[0][0] */
.Lgf2_elim_row_loop:
    cmpq   %r13, %r10
    jge    .Lgf2_next_col
    cmpq   %r8, %r10
    je     .Lgf2_elim_row_next
    cmpl   $1, (%r11, %r8, 4)
    jne    .Lgf2_elim_row_next
    xorq   %rbx, %rbx             /* j = 0 */
.Lgf2_xor_loop:
    cmpq   %r14, %rbx
    jge    .Lgf2_elim_row_next
    movl   (%r9, %rbx, 4), %eax
    xorl   %eax, (%r11, %rbx, 4)
    incq   %rbx
    jmp    .Lgf2_xor_loop

.Lgf2_elim_row_next:
    addq   %r15, %r11
    incq   %r10
    jmp    .Lgf2_elim_row_loop

.Lgf2_next_col:
    addq   %r15, %r9
    incq   %r8
    jmp    .Lgf2_col_loop

.Lgf2_invertible:
    movl   $1, %eax
    jmp    .Lgf2_done

.Lgf2_singular:
    xorl   %eax, %eax

.Lgf2_done:
    popq   %r15
    popq   %r14
    popq   %r13
    popq   %r12
    popq   %rbx
    ret

/* -------------------------------------------------------------------------
 * void multiplyMatrixAsm(int *result, const int *m1, const int *m2,
 *                        int m, int n, int p)
 * Computes result[m][p] = m1[m][n] * m2[n][p].
 * ------------------------------------------------------------------------- */
.globl multiplyMatrixAsm
multiplyMatrixAsm:
    pushq  %rbp
    movq   %rsp, %rbp
    pushq  %rbx
    pushq  %r12
    pushq  %r13
    pushq  %r14
    pushq  %r15

    movq   ARG1, %r12             /* r12 = result */
    movq   ARG2, %r13             /* r13 = m1 */
    movq   ARG3, %r14             /* r14 = m2 */
    movslq ARG4D, %r15            /* r15 = m */
#if defined(_WIN32) || defined(__CYGWIN__)
    movslq 48(%rbp), %rbx         /* rbx = n (5th arg on Win64 stack) */
    movslq 56(%rbp), %rcx         /* rcx = p (6th arg on Win64 stack) */
#else
    movslq %r8d, %rbx             /* rbx = n */
    movslq %r9d, %rcx             /* rcx = p */
#endif

    testq  %r12, %r12
    jz     .Lmul_done

    xorq   %r8, %r8               /* i = 0 */
.Lmul_i_loop:
    cmpq   %r15, %r8
    jge    .Lmul_done
    xorq   %r9, %r9               /* j = 0 */
.Lmul_j_loop:
    cmpq   %rcx, %r9
    jge    .Lmul_i_next
    xorl   %eax, %eax             /* sum = 0 */
    leaq   (%r14, %r9, 4), %r11   /* b_cur = &m2[0][j] */
    xorq   %r10, %r10             /* k = 0 */
.Lmul_k_loop:
    cmpq   %rbx, %r10
    jge    .Lmul_store
    movl   (%r13, %r10, 4), %edx  /* edx = m1[i][k] */
    imull  (%r11), %edx           /* edx *= m2[k][j] */
    addl   %edx, %eax             /* sum += edx */
    leaq   (%r11, %rcx, 4), %r11  /* b_cur += p * 4 */
    incq   %r10
    jmp    .Lmul_k_loop

.Lmul_store:
    movl   %eax, (%r12)           /* result[i][j] = sum */
    addq   $4, %r12
    incq   %r9
    jmp    .Lmul_j_loop

.Lmul_i_next:
    leaq   (%r13, %rbx, 4), %r13  /* a_row += n * 4 */
    incq   %r8
    jmp    .Lmul_i_loop

.Lmul_done:
    popq   %r15
    popq   %r14
    popq   %r13
    popq   %r12
    popq   %rbx
    popq   %rbp
    ret

#endif /* __x86_64__ || _M_X64 */

#if defined(__linux__) && defined(__ELF__)
.section .note.GNU-stack,"",@progbits
#endif
