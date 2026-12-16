#ifndef MCELIECE_ASM_H
#define MCELIECE_ASM_H

// Standalone x86-64 assembly routines implemented in mceliece_asm.S
void swapRowsAsm(int *rowA, int *rowB, int len);
void byteToBitsAsm(unsigned char byte, int *out8);
unsigned char bitsToByteAsm(const int *in8);
int arraysEqualAsm(const int *a, const int *b, int len);
int allZerosAsm(const int *d, int size);
void bitFlipAsm(int *C, int size, int n);
void modTwoMatrixAsm(int *matrix, int total);
void multiplyMatrixAsm(int *result, const int *m1, const int *m2, int m, int n, int p);
int syndromeLookupAsm(const int *H, const int *d);
int gf2ReduceAsm(int *aug, int n);

#endif // MCELIECE_ASM_H
