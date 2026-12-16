#ifdef _WIN32
#include <windows.h>
#else
#include <limits.h>
#ifndef MAX_PATH
#define MAX_PATH 4096
#endif
#endif

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

// Function to open the "Choose File" dialog
#define ROWS 4
#define COLS 8
#define ROWS_G 4
#define COLS_G 8
#define ROWS_H 4
#define COLS_H 8
#define N 8

typedef struct PrivateKey {
    int(*G)[8];
    int(*H)[8];
    int(*S)[4];
    int(*P)[8];
    int(*GPRIME)[8];
} privateKey1, *privateKEYPTR;

int length = 0;

// Gauss-Jordan elimination over GF(2).
// Returns 1 if mat is invertible over GF(2) and writes its inverse into inv; returns 0 if singular.
int invertMatrixGF2(int n, int mat[n][n], int inv[n][n]) {
    int aug[n][2 * n];

    for (int i = 0; i < n; ++i) {
        for (int j = 0; j < n; ++j) {
            aug[i][j] = ((mat[i][j] % 2) + 2) % 2;
            aug[i][n + j] = (i == j) ? 1 : 0;
        }
    }

    for (int col = 0; col < n; ++col) {
        int pivot = -1;
        for (int row = col; row < n; ++row) {
            if (aug[row][col] == 1) {
                pivot = row;
                break;
            }
        }
        if (pivot == -1) {
            return 0; // Matrix is singular over GF(2)
        }

        if (pivot != col) {
            for (int j = 0; j < 2 * n; ++j) {
                int tmp = aug[col][j];
                aug[col][j] = aug[pivot][j];
                aug[pivot][j] = tmp;
            }
        }

        for (int row = 0; row < n; ++row) {
            if (row != col && aug[row][col] == 1) {
                for (int j = 0; j < 2 * n; ++j) {
                    aug[row][j] ^= aug[col][j];
                }
            }
        }
    }

    for (int i = 0; i < n; ++i) {
        for (int j = 0; j < n; ++j) {
            inv[i][j] = aug[i][n + j];
        }
    }

    return 1;
}

// Function to find the GF(2) inverse of an 8x8 matrix (for a permutation matrix, this equals its transpose)
void inverse8(int(*mat)[8], int(*inv)[8]) {
    if (!invertMatrixGF2(8, mat, inv)) {
        printf("Matrix is singular over GF(2); inverse does not exist.\n");
    }
}

// Function to find the GF(2) inverse of a 4x4 matrix
void inverse(int(*mat)[4], int(*inv)[4]) {
    if (!invertMatrixGF2(4, mat, inv)) {
        printf("Matrix is singular over GF(2); inverse does not exist.\n");
    }
}

void multiplyMatrix(int m, int n, int p, int result[m][p], int m1[m][n], int m2[n][p]) {
    if (!result) {
        return;
    }

    for (int i = 0; i < m; i++) {
        for (int j = 0; j < p; j++) {
            int sum = 0;
            for (int k = 0; k < n; k++) {
                sum += m1[i][k] * m2[k][j];
            }
            result[i][j] = sum;
        }
    }
}

void modTwoMatrix(int row, int col, int matrix[row][col]) {
    for (int i = 0; i < row; i++) {
        for (int j = 0; j < col; j++) {
            matrix[i][j] = ((matrix[i][j] % 2) + 2) % 2;
        }
    }
}

void bitFlip(int *C, int size, int n) {
    if (n == 0) {
        return; // No flip
    }

    if (n == -1) {
        n = (rand() % size) + 1; // Random 1-based index between 1 and size
    }

    if (n < 1 || n > size) {
        return;
    }

    C[n - 1] ^= 1;
}

void genSMatrix(privateKEYPTR p1, int k) {
    int invCheck[4][4];
    while (1) {
        // Generate a random matrix with binary entries (0 or 1)
        for (int i = 0; i < k; i++) {
            for (int j = 0; j < k; j++) {
                p1->S[i][j] = rand() % 2;
            }
        }

        // Check if the matrix is invertible over GF(2)
        if (invertMatrixGF2(k, p1->S, invCheck)) {
            return;
        }
    }
}

void genPMatrix(privateKEYPTR p1, int n, int keep) {
    // Initialize the identity matrix
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            p1->P[i][j] = (i == j) ? 1 : 0;
        }
    }

    // Apply a random permutation (Fisher-Yates shuffle)
    if (!keep) {
        for (int i = n - 1; i > 0; i--) {
            int j = rand() % (i + 1);
            if (i != j) {
                for (int k = 0; k < n; k++) {
                    int temp = p1->P[i][k];
                    p1->P[i][k] = p1->P[j][k];
                    p1->P[j][k] = temp;
                }
            }
        }
    }
}

int chooseFile(char* filePath) {
#ifdef _WIN32
    OPENFILENAME ofn; // Structure for file dialog
    char szFile[MAX_PATH]; // Buffer to store the selected file path

    ZeroMemory(&ofn, sizeof(ofn));
    ofn.lStructSize = sizeof(ofn);
    ofn.hwndOwner = NULL; // Handle to the parent window (or NULL)
    ofn.lpstrFile = szFile;
    ofn.nMaxFile = sizeof(szFile);
    ofn.lpstrFilter = "All Files\0*.*\0"; // Filter for file types
    ofn.Flags = OFN_PATHMUSTEXIST | OFN_FILEMUSTEXIST;

    if (GetOpenFileName(&ofn)) {
        strcpy(filePath, szFile); // Store the selected file path
        return 1; // File chosen successfully
    }
    return 0; // User canceled the dialog
#else
    printf("Enter path to file: ");
    if (fgets(filePath, MAX_PATH, stdin) != NULL) {
        size_t len = strlen(filePath);
        while (len > 0 && (filePath[len - 1] == '\n' || filePath[len - 1] == '\r')) {
            filePath[--len] = '\0';
        }
        return len > 0 ? 1 : 0;
    }
    return 0;
#endif
}

// Function to read the file and convert it to an array of bits
int* readFileAndConvertToBits(const char* filePath) {
    FILE* file = fopen(filePath, "rb");
    if (!file) {
        printf("Error opening file: %s\n", filePath);
        return NULL;
    }

    size_t capacity = 64;
    int* arr = (int*)malloc(capacity * sizeof(int));
    if (!arr) {
        fclose(file);
        return NULL;
    }

    int index = 0;
    unsigned char byte;
    while (fread(&byte, sizeof(byte), 1, file) == 1) {
        if ((size_t)(index + 8) > capacity) {
            capacity *= 2;
            int* arrTEMP = (int*)realloc(arr, capacity * sizeof(int));
            if (!arrTEMP) {
                free(arr);
                fclose(file);
                return NULL;
            }
            arr = arrTEMP;
        }
        // Process each bit in the byte (LSB first)
        for (int i = 0; i < 8; i++) {
            arr[index++] = (byte >> i) & 1;
        }
    }

    length = index;
    fclose(file);
    return arr;
}

// Function to convert an array of bits back into bytes and write to a file
int writeBitsToFile(const char* filePath, const int* bits, int numBits) {
    FILE* file = fopen(filePath, "wb");
    if (!file) {
        printf("Error opening output file: %s\n", filePath);
        return 0;
    }

    for (int i = 0; i + 7 < numBits; i += 8) {
        unsigned char byte = 0;
        for (int b = 0; b < 8; ++b) {
            byte |= (unsigned char)((bits[i + b] & 1) << b);
        }
        fwrite(&byte, sizeof(byte), 1, file);
    }

    fclose(file);
    return 1;
}

void gprime(struct PrivateKey* privateKey) {
    int (*sg)[8] = malloc(sizeof(int[4][8]));
    multiplyMatrix(4, 4, 8, sg, privateKey->S, privateKey->G);
    modTwoMatrix(4, 8, sg);
    multiplyMatrix(4, 8, 8, privateKey->GPRIME, sg, privateKey->P);
    modTwoMatrix(4, 8, privateKey->GPRIME);
    free(sg);
}

int all_zeros(const int* d, int size) {
    for (int i = 0; i < size; ++i) {
        if (d[i] != 0) {
            return 0; // Not all zeros
        }
    }
    return 1; // All zeros
}

// Function to perform syndrome lookup against columns of H (4x8)
int syndromeLookup(int(*H)[8], int(*d)[1]) {
    int s[4];
    for (int i = 0; i < 4; ++i) {
        s[i] = d[i][0];
    }

    if (all_zeros(s, 4)) {
        return 0; // No error
    }

    // Match syndrome vector s against each column of H
    for (int col = 0; col < 8; ++col) {
        int match = 1;
        for (int row = 0; row < 4; ++row) {
            if (s[row] != H[row][col]) {
                match = 0;
                break;
            }
        }
        if (match) {
            return col + 1; // 1-based bit index to flip
        }
    }

    return 0; // Not found in syndrome table
}

void decrypt(privateKEYPTR p1, int(*c)[8], int(*res)[4]) {
    int (*cHat)[8] = malloc(sizeof(int[1][8]));
    int (*inversedP)[8] = malloc(sizeof(int[8][8]));
    int (*transpose)[1] = malloc(sizeof(int[8][1]));
    int (*CH)[1] = malloc(sizeof(int[4][1]));
    int (*m1)[4] = malloc(sizeof(int[1][4]));
    int (*inversedS)[4] = malloc(sizeof(int[4][4]));

    // 1. Compute cHat = c * P^{-1} (mod 2)
    inverse8(p1->P, inversedP);
    multiplyMatrix(1, 8, 8, cHat, c, inversedP);
    modTwoMatrix(1, 8, cHat);

    // 2. Compute syndrome CH = H * cHat^T (mod 2)
    for (int j = 0; j < 8; ++j) {
        transpose[j][0] = cHat[0][j];
    }
    multiplyMatrix(4, 8, 1, CH, p1->H, transpose);
    modTwoMatrix(4, 1, CH);

    // 3. Correct single-bit error using syndrome lookup
    int syndrome = syndromeLookup(p1->H, CH);
    bitFlip(cHat[0], 8, syndrome);

    // 4. Extract m1 = m * S (first 4 bits of systematic codeword)
    for (int i = 0; i < 4; ++i) {
        m1[0][i] = cHat[0][i] & 1;
    }

    // 5. Recover m = m1 * S^{-1} (mod 2)
    inverse(p1->S, inversedS);
    multiplyMatrix(1, 4, 4, res, m1, inversedS);
    modTwoMatrix(1, 4, res);

    free(CH);
    free(m1);
    free(cHat);
    free(inversedS);
    free(inversedP);
    free(transpose);
}

int* decrpytFull(privateKEYPTR p1) {
    int countFOR = 0;
    int countFOR2 = 0;

    int* m = (int*)malloc(sizeof(int) * length * 2);
    FILE* fp = fopen("Chipher.txt", "r");
    if (fp == NULL) {
        printf("Error opening the file %s\n", "Chipher.txt");
        free(m);
        return NULL;
    }

    for (int i = 0; i < length * 2; i++) {
        int ch = fgetc(fp);
        if (ch == EOF) {
            printf("Unexpected end of ciphertext file.\n");
            fclose(fp);
            free(m);
            return NULL;
        }
        m[i] = ch - '0';
    }
    fclose(fp);

    int (*SubArr)[8] = malloc(sizeof(int[1][8]));
    int* decodedI = (int*)calloc((size_t)length, sizeof(int));

    for (int i = 0; i < length / 4; i++) {
        for (int j = 0; j < 8; j++) {
            SubArr[0][j] = m[countFOR2++];
        }
        int (*dec)[4] = malloc(sizeof(int[1][4]));
        decrypt(p1, SubArr, dec);
        for (int j = 0; j < 4; ++j) {
            decodedI[countFOR++] = dec[0][j] & 1;
        }
        free(dec);
    }

    printf("Decrypted bits:\n");
    for (int i = 0; i < length; ++i) {
        printf("%d, ", decodedI[i]);
    }
    printf("\n");

    if (writeBitsToFile("Decrypted.txt", decodedI, length)) {
        printf("Decrypted output written to Decrypted.txt\n");
    }

    free(m);
    free(SubArr);
    return decodedI;
}

void encrypt(int(*c)[8], int(*m)[4], struct PrivateKey* p1) {
    // Generate a random 1-bit error position in 1..8
    int z = (rand() % 8) + 1;

    // Multiply m by GPrime (mod 2)
    multiplyMatrix(1, 4, 8, c, m, p1->GPRIME);
    modTwoMatrix(1, 8, c);

    // Apply single-bit error
    bitFlip(c[0], 8, z);
}

void encryptFull(int cipheri[], privateKey1* p1, const int* m) {
    gprime(p1);

    int (*SubArr)[4] = malloc(sizeof(int[1][4]));
    for (int i = 0; i < length / 4; i++) {
        for (int j = 0; j < 4; j++) {
            SubArr[0][j] = m[i * 4 + j];
        }
        int (*c)[8] = malloc(sizeof(int[1][8]));
        encrypt(c, SubArr, p1);

        for (int j = 0; j < 8; ++j) {
            cipheri[i * 8 + j] = c[0][j];
        }
        free(c);
    }
    free(SubArr);

    FILE* fp = fopen("Chipher.txt", "w");
    if (fp == NULL) {
        printf("Error opening the file %s\n", "Chipher.txt");
        return;
    }
    for (int i = 0; i < length * 2; i++) {
        fputc(cipheri[i] + '0', fp);
    }
    fclose(fp);
}

int main(int argc, char* argv[]) {
    srand((unsigned int)time(NULL));

    char filePath[MAX_PATH];
    int* arrayFile = NULL;

    if (argc > 1) {
        strncpy(filePath, argv[1], MAX_PATH - 1);
        filePath[MAX_PATH - 1] = '\0';
        printf("File chosen: %s\n", filePath);
        arrayFile = readFileAndConvertToBits(filePath);
    } else if (chooseFile(filePath)) {
        printf("File chosen: %s\n", filePath);
        arrayFile = readFileAndConvertToBits(filePath);
    } else {
        printf("User canceled the file selection.\n");
        return 1;
    }

    if (!arrayFile) {
        return 1;
    }

    printf("Original bits:\n");
    for (int i = 0; i < length; ++i) {
        printf("%d, ", arrayFile[i]);
    }
    printf("\n");

    privateKEYPTR p1 = (struct PrivateKey*)malloc(sizeof(struct PrivateKey));
    int G[4][8] = {
        {1, 0, 0, 0, 0, 1, 1, 1},
        {0, 1, 0, 0, 1, 0, 1, 1},
        {0, 0, 1, 0, 1, 1, 0, 1},
        {0, 0, 0, 1, 1, 1, 1, 0}
    };

    int H[ROWS_H][COLS_H] = {
        {0, 1, 1, 1, 1, 0, 0, 0},
        {1, 0, 1, 1, 0, 1, 0, 0},
        {1, 1, 0, 1, 0, 0, 1, 0},
        {1, 1, 1, 0, 0, 0, 0, 1}
    };

    p1->P = malloc(sizeof(int[8][8]));
    p1->G = malloc(sizeof(int[4][8]));
    p1->H = malloc(sizeof(int[4][8]));
    p1->S = malloc(sizeof(int[4][4]));
    p1->GPRIME = malloc(sizeof(int[4][8]));

    for (int t = 0; t < ROWS_H; t++) {
        for (int j = 0; j < COLS_H; j++) {
            (p1->H)[t][j] = H[t][j];
            (p1->G)[t][j] = G[t][j];
        }
    }

    genSMatrix(p1, 4);
    genPMatrix(p1, 8, 0);
    gprime(p1);

    printf("len is : %d \n", length);
    int* cipheri = (int*)malloc(sizeof(int) * length * 2);
    encryptFull(cipheri, p1, arrayFile);

    printf("Ciphertext bits:\n");
    for (int i = 0; i < length * 2; ++i) {
        printf("%d, ", cipheri[i]);
    }
    printf("\n");

    int* decodedI = decrpytFull(p1);
    if (decodedI) {
        int match = 1;
        for (int i = 0; i < length; ++i) {
            if (decodedI[i] != arrayFile[i]) {
                match = 0;
                break;
            }
        }
        printf("Decryption %s (%d bits).\n", match ? "SUCCEEDED" : "FAILED", length);
        free(decodedI);
    }

    free(cipheri);
    free(arrayFile);
    free(p1->G);
    free(p1->H);
    free(p1->S);
    free(p1->P);
    free(p1->GPRIME);
    free(p1);
    return 0;
}


