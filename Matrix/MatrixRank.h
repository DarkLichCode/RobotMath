#ifndef ROBOTMATH_MATRIXRANK_H
#define ROBOTMATH_MATRIXRANK_H

#include <float.h>
#include <math.h>

#include "MatrixTypes.h"

#define RM_DEFINE_MATRIX_RANK(T, R, C, S, ABS, EPS) \
static inline int                                  \
Matrix##R##x##C##S##_Rank(Matrix##R##x##C##S a)    \
{                                                   \
    int rank = 0;                                   \
    T scale = (T)0;                                 \
                                                    \
    for (int i = 0; i < R; i++) {                   \
        for (int j = 0; j < C; j++) {               \
            T value = ABS(a.data[i][j]);            \
                                                    \
            if (!isfinite(value)) {                 \
                return -1;                          \
            }                                       \
                                                    \
            if (value > scale) {                    \
                scale = value;                      \
            }                                       \
        }                                           \
    }                                               \
                                                    \
    if (scale == (T)0) {                            \
        return 0;                                   \
    }                                               \
                                                    \
    T tolerance = (T)(EPS) *                        \
                  (T)((R) > (C) ? (R) : (C));       \
                                                    \
    int limit = (R) < (C) ? (R) : (C);             \
                                                    \
    for (int k = 0; k < limit; k++) {               \
                                                    \
        int pivotRow = k;                           \
        int pivotCol = k;                           \
        T max = (T)0;                               \
                                                    \
        /* Find the largest pivot */                \
        for (int i = k; i < R; i++) {               \
            for (int j = k; j < C; j++) {           \
                T value = ABS(a.data[i][j]);        \
                                                    \
                if (value > max) {                  \
                    max = value;                    \
                    pivotRow = i;                   \
                    pivotCol = j;                   \
                }                                   \
            }                                       \
        }                                           \
                                                    \
        /* No valid pivot remains */                \
        if (max == (T)0 ||                          \
            max / scale <= tolerance) {             \
            break;                                  \
        }                                           \
                                                    \
        /* Swap rows */                             \
        if (pivotRow != k) {                        \
            for (int j = 0; j < C; j++) {           \
                T temp = a.data[k][j];             \
                a.data[k][j] = a.data[pivotRow][j]; \
                a.data[pivotRow][j] = temp;         \
            }                                       \
        }                                           \
                                                    \
        /* Swap columns */                          \
        if (pivotCol != k) {                        \
            for (int i = 0; i < R; i++) {           \
                T temp = a.data[i][k];             \
                a.data[i][k] = a.data[i][pivotCol]; \
                a.data[i][pivotCol] = temp;         \
            }                                       \
        }                                           \
                                                    \
        T diagonal = a.data[k][k];                 \
                                                    \
        /* Forward elimination */                   \
        for (int i = k + 1; i < R; i++) {           \
            T factor = a.data[i][k] / diagonal;     \
            a.data[i][k] = (T)0;                    \
                                                    \
            if (factor == (T)0) {                   \
                continue;                           \
            }                                       \
                                                    \
            for (int j = k + 1; j < C; j++) {       \
                a.data[i][j] -=                     \
                    factor * a.data[k][j];         \
                                                    \
                if (!isfinite(a.data[i][j])) {      \
                    return -1;                      \
                }                                   \
            }                                       \
        }                                           \
                                                    \
        rank++;                                     \
    }                                               \
                                                    \
    return rank;                                    \
}

#define RM_DEFINE_MATRIX_RANK_TYPES(R, C) \
    RM_DEFINE_MATRIX_RANK(                \
        float, R, C, F, fabsf, FLT_EPSILON) \
    RM_DEFINE_MATRIX_RANK(                \
        double, R, C, D, fabs, DBL_EPSILON)


RM_DEFINE_MATRIX_RANK_TYPES(1, 1)
RM_DEFINE_MATRIX_RANK_TYPES(1, 2)
RM_DEFINE_MATRIX_RANK_TYPES(1, 3)
RM_DEFINE_MATRIX_RANK_TYPES(1, 4)
RM_DEFINE_MATRIX_RANK_TYPES(1, 5)
RM_DEFINE_MATRIX_RANK_TYPES(1, 6)
RM_DEFINE_MATRIX_RANK_TYPES(1, 7)
RM_DEFINE_MATRIX_RANK_TYPES(1, 8)
RM_DEFINE_MATRIX_RANK_TYPES(1, 9)
RM_DEFINE_MATRIX_RANK_TYPES(1, 10)
RM_DEFINE_MATRIX_RANK_TYPES(1, 11)
RM_DEFINE_MATRIX_RANK_TYPES(1, 12)
RM_DEFINE_MATRIX_RANK_TYPES(1, 13)
RM_DEFINE_MATRIX_RANK_TYPES(1, 14)
RM_DEFINE_MATRIX_RANK_TYPES(1, 15)
RM_DEFINE_MATRIX_RANK_TYPES(1, 16)
RM_DEFINE_MATRIX_RANK_TYPES(2, 1)
RM_DEFINE_MATRIX_RANK_TYPES(2, 2)
RM_DEFINE_MATRIX_RANK_TYPES(2, 3)
RM_DEFINE_MATRIX_RANK_TYPES(2, 4)
RM_DEFINE_MATRIX_RANK_TYPES(2, 5)
RM_DEFINE_MATRIX_RANK_TYPES(2, 6)
RM_DEFINE_MATRIX_RANK_TYPES(2, 7)
RM_DEFINE_MATRIX_RANK_TYPES(2, 8)
RM_DEFINE_MATRIX_RANK_TYPES(2, 9)
RM_DEFINE_MATRIX_RANK_TYPES(2, 10)
RM_DEFINE_MATRIX_RANK_TYPES(2, 11)
RM_DEFINE_MATRIX_RANK_TYPES(2, 12)
RM_DEFINE_MATRIX_RANK_TYPES(2, 13)
RM_DEFINE_MATRIX_RANK_TYPES(2, 14)
RM_DEFINE_MATRIX_RANK_TYPES(2, 15)
RM_DEFINE_MATRIX_RANK_TYPES(2, 16)
RM_DEFINE_MATRIX_RANK_TYPES(3, 1)
RM_DEFINE_MATRIX_RANK_TYPES(3, 2)
RM_DEFINE_MATRIX_RANK_TYPES(3, 3)
RM_DEFINE_MATRIX_RANK_TYPES(3, 4)
RM_DEFINE_MATRIX_RANK_TYPES(3, 5)
RM_DEFINE_MATRIX_RANK_TYPES(3, 6)
RM_DEFINE_MATRIX_RANK_TYPES(3, 7)
RM_DEFINE_MATRIX_RANK_TYPES(3, 8)
RM_DEFINE_MATRIX_RANK_TYPES(3, 9)
RM_DEFINE_MATRIX_RANK_TYPES(3, 10)
RM_DEFINE_MATRIX_RANK_TYPES(3, 11)
RM_DEFINE_MATRIX_RANK_TYPES(3, 12)
RM_DEFINE_MATRIX_RANK_TYPES(3, 13)
RM_DEFINE_MATRIX_RANK_TYPES(3, 14)
RM_DEFINE_MATRIX_RANK_TYPES(3, 15)
RM_DEFINE_MATRIX_RANK_TYPES(3, 16)
RM_DEFINE_MATRIX_RANK_TYPES(4, 1)
RM_DEFINE_MATRIX_RANK_TYPES(4, 2)
RM_DEFINE_MATRIX_RANK_TYPES(4, 3)
RM_DEFINE_MATRIX_RANK_TYPES(4, 4)
RM_DEFINE_MATRIX_RANK_TYPES(4, 5)
RM_DEFINE_MATRIX_RANK_TYPES(4, 6)
RM_DEFINE_MATRIX_RANK_TYPES(4, 7)
RM_DEFINE_MATRIX_RANK_TYPES(4, 8)
RM_DEFINE_MATRIX_RANK_TYPES(4, 9)
RM_DEFINE_MATRIX_RANK_TYPES(4, 10)
RM_DEFINE_MATRIX_RANK_TYPES(4, 11)
RM_DEFINE_MATRIX_RANK_TYPES(4, 12)
RM_DEFINE_MATRIX_RANK_TYPES(4, 13)
RM_DEFINE_MATRIX_RANK_TYPES(4, 14)
RM_DEFINE_MATRIX_RANK_TYPES(4, 15)
RM_DEFINE_MATRIX_RANK_TYPES(4, 16)
RM_DEFINE_MATRIX_RANK_TYPES(5, 1)
RM_DEFINE_MATRIX_RANK_TYPES(5, 2)
RM_DEFINE_MATRIX_RANK_TYPES(5, 3)
RM_DEFINE_MATRIX_RANK_TYPES(5, 4)
RM_DEFINE_MATRIX_RANK_TYPES(5, 5)
RM_DEFINE_MATRIX_RANK_TYPES(5, 6)
RM_DEFINE_MATRIX_RANK_TYPES(5, 7)
RM_DEFINE_MATRIX_RANK_TYPES(5, 8)
RM_DEFINE_MATRIX_RANK_TYPES(5, 9)
RM_DEFINE_MATRIX_RANK_TYPES(5, 10)
RM_DEFINE_MATRIX_RANK_TYPES(5, 11)
RM_DEFINE_MATRIX_RANK_TYPES(5, 12)
RM_DEFINE_MATRIX_RANK_TYPES(5, 13)
RM_DEFINE_MATRIX_RANK_TYPES(5, 14)
RM_DEFINE_MATRIX_RANK_TYPES(5, 15)
RM_DEFINE_MATRIX_RANK_TYPES(5, 16)
RM_DEFINE_MATRIX_RANK_TYPES(6, 1)
RM_DEFINE_MATRIX_RANK_TYPES(6, 2)
RM_DEFINE_MATRIX_RANK_TYPES(6, 3)
RM_DEFINE_MATRIX_RANK_TYPES(6, 4)
RM_DEFINE_MATRIX_RANK_TYPES(6, 5)
RM_DEFINE_MATRIX_RANK_TYPES(6, 6)
RM_DEFINE_MATRIX_RANK_TYPES(6, 7)
RM_DEFINE_MATRIX_RANK_TYPES(6, 8)
RM_DEFINE_MATRIX_RANK_TYPES(6, 9)
RM_DEFINE_MATRIX_RANK_TYPES(6, 10)
RM_DEFINE_MATRIX_RANK_TYPES(6, 11)
RM_DEFINE_MATRIX_RANK_TYPES(6, 12)
RM_DEFINE_MATRIX_RANK_TYPES(6, 13)
RM_DEFINE_MATRIX_RANK_TYPES(6, 14)
RM_DEFINE_MATRIX_RANK_TYPES(6, 15)
RM_DEFINE_MATRIX_RANK_TYPES(6, 16)
RM_DEFINE_MATRIX_RANK_TYPES(7, 1)
RM_DEFINE_MATRIX_RANK_TYPES(7, 2)
RM_DEFINE_MATRIX_RANK_TYPES(7, 3)
RM_DEFINE_MATRIX_RANK_TYPES(7, 4)
RM_DEFINE_MATRIX_RANK_TYPES(7, 5)
RM_DEFINE_MATRIX_RANK_TYPES(7, 6)
RM_DEFINE_MATRIX_RANK_TYPES(7, 7)
RM_DEFINE_MATRIX_RANK_TYPES(7, 8)
RM_DEFINE_MATRIX_RANK_TYPES(7, 9)
RM_DEFINE_MATRIX_RANK_TYPES(7, 10)
RM_DEFINE_MATRIX_RANK_TYPES(7, 11)
RM_DEFINE_MATRIX_RANK_TYPES(7, 12)
RM_DEFINE_MATRIX_RANK_TYPES(7, 13)
RM_DEFINE_MATRIX_RANK_TYPES(7, 14)
RM_DEFINE_MATRIX_RANK_TYPES(7, 15)
RM_DEFINE_MATRIX_RANK_TYPES(7, 16)
RM_DEFINE_MATRIX_RANK_TYPES(8, 1)
RM_DEFINE_MATRIX_RANK_TYPES(8, 2)
RM_DEFINE_MATRIX_RANK_TYPES(8, 3)
RM_DEFINE_MATRIX_RANK_TYPES(8, 4)
RM_DEFINE_MATRIX_RANK_TYPES(8, 5)
RM_DEFINE_MATRIX_RANK_TYPES(8, 6)
RM_DEFINE_MATRIX_RANK_TYPES(8, 7)
RM_DEFINE_MATRIX_RANK_TYPES(8, 8)
RM_DEFINE_MATRIX_RANK_TYPES(8, 9)
RM_DEFINE_MATRIX_RANK_TYPES(8, 10)
RM_DEFINE_MATRIX_RANK_TYPES(8, 11)
RM_DEFINE_MATRIX_RANK_TYPES(8, 12)
RM_DEFINE_MATRIX_RANK_TYPES(8, 13)
RM_DEFINE_MATRIX_RANK_TYPES(8, 14)
RM_DEFINE_MATRIX_RANK_TYPES(8, 15)
RM_DEFINE_MATRIX_RANK_TYPES(8, 16)
RM_DEFINE_MATRIX_RANK_TYPES(9, 1)
RM_DEFINE_MATRIX_RANK_TYPES(9, 2)
RM_DEFINE_MATRIX_RANK_TYPES(9, 3)
RM_DEFINE_MATRIX_RANK_TYPES(9, 4)
RM_DEFINE_MATRIX_RANK_TYPES(9, 5)
RM_DEFINE_MATRIX_RANK_TYPES(9, 6)
RM_DEFINE_MATRIX_RANK_TYPES(9, 7)
RM_DEFINE_MATRIX_RANK_TYPES(9, 8)
RM_DEFINE_MATRIX_RANK_TYPES(9, 9)
RM_DEFINE_MATRIX_RANK_TYPES(9, 10)
RM_DEFINE_MATRIX_RANK_TYPES(9, 11)
RM_DEFINE_MATRIX_RANK_TYPES(9, 12)
RM_DEFINE_MATRIX_RANK_TYPES(9, 13)
RM_DEFINE_MATRIX_RANK_TYPES(9, 14)
RM_DEFINE_MATRIX_RANK_TYPES(9, 15)
RM_DEFINE_MATRIX_RANK_TYPES(9, 16)
RM_DEFINE_MATRIX_RANK_TYPES(10, 1)
RM_DEFINE_MATRIX_RANK_TYPES(10, 2)
RM_DEFINE_MATRIX_RANK_TYPES(10, 3)
RM_DEFINE_MATRIX_RANK_TYPES(10, 4)
RM_DEFINE_MATRIX_RANK_TYPES(10, 5)
RM_DEFINE_MATRIX_RANK_TYPES(10, 6)
RM_DEFINE_MATRIX_RANK_TYPES(10, 7)
RM_DEFINE_MATRIX_RANK_TYPES(10, 8)
RM_DEFINE_MATRIX_RANK_TYPES(10, 9)
RM_DEFINE_MATRIX_RANK_TYPES(10, 10)
RM_DEFINE_MATRIX_RANK_TYPES(10, 11)
RM_DEFINE_MATRIX_RANK_TYPES(10, 12)
RM_DEFINE_MATRIX_RANK_TYPES(10, 13)
RM_DEFINE_MATRIX_RANK_TYPES(10, 14)
RM_DEFINE_MATRIX_RANK_TYPES(10, 15)
RM_DEFINE_MATRIX_RANK_TYPES(10, 16)
RM_DEFINE_MATRIX_RANK_TYPES(11, 1)
RM_DEFINE_MATRIX_RANK_TYPES(11, 2)
RM_DEFINE_MATRIX_RANK_TYPES(11, 3)
RM_DEFINE_MATRIX_RANK_TYPES(11, 4)
RM_DEFINE_MATRIX_RANK_TYPES(11, 5)
RM_DEFINE_MATRIX_RANK_TYPES(11, 6)
RM_DEFINE_MATRIX_RANK_TYPES(11, 7)
RM_DEFINE_MATRIX_RANK_TYPES(11, 8)
RM_DEFINE_MATRIX_RANK_TYPES(11, 9)
RM_DEFINE_MATRIX_RANK_TYPES(11, 10)
RM_DEFINE_MATRIX_RANK_TYPES(11, 11)
RM_DEFINE_MATRIX_RANK_TYPES(11, 12)
RM_DEFINE_MATRIX_RANK_TYPES(11, 13)
RM_DEFINE_MATRIX_RANK_TYPES(11, 14)
RM_DEFINE_MATRIX_RANK_TYPES(11, 15)
RM_DEFINE_MATRIX_RANK_TYPES(11, 16)
RM_DEFINE_MATRIX_RANK_TYPES(12, 1)
RM_DEFINE_MATRIX_RANK_TYPES(12, 2)
RM_DEFINE_MATRIX_RANK_TYPES(12, 3)
RM_DEFINE_MATRIX_RANK_TYPES(12, 4)
RM_DEFINE_MATRIX_RANK_TYPES(12, 5)
RM_DEFINE_MATRIX_RANK_TYPES(12, 6)
RM_DEFINE_MATRIX_RANK_TYPES(12, 7)
RM_DEFINE_MATRIX_RANK_TYPES(12, 8)
RM_DEFINE_MATRIX_RANK_TYPES(12, 9)
RM_DEFINE_MATRIX_RANK_TYPES(12, 10)
RM_DEFINE_MATRIX_RANK_TYPES(12, 11)
RM_DEFINE_MATRIX_RANK_TYPES(12, 12)
RM_DEFINE_MATRIX_RANK_TYPES(12, 13)
RM_DEFINE_MATRIX_RANK_TYPES(12, 14)
RM_DEFINE_MATRIX_RANK_TYPES(12, 15)
RM_DEFINE_MATRIX_RANK_TYPES(12, 16)
RM_DEFINE_MATRIX_RANK_TYPES(13, 1)
RM_DEFINE_MATRIX_RANK_TYPES(13, 2)
RM_DEFINE_MATRIX_RANK_TYPES(13, 3)
RM_DEFINE_MATRIX_RANK_TYPES(13, 4)
RM_DEFINE_MATRIX_RANK_TYPES(13, 5)
RM_DEFINE_MATRIX_RANK_TYPES(13, 6)
RM_DEFINE_MATRIX_RANK_TYPES(13, 7)
RM_DEFINE_MATRIX_RANK_TYPES(13, 8)
RM_DEFINE_MATRIX_RANK_TYPES(13, 9)
RM_DEFINE_MATRIX_RANK_TYPES(13, 10)
RM_DEFINE_MATRIX_RANK_TYPES(13, 11)
RM_DEFINE_MATRIX_RANK_TYPES(13, 12)
RM_DEFINE_MATRIX_RANK_TYPES(13, 13)
RM_DEFINE_MATRIX_RANK_TYPES(13, 14)
RM_DEFINE_MATRIX_RANK_TYPES(13, 15)
RM_DEFINE_MATRIX_RANK_TYPES(13, 16)
RM_DEFINE_MATRIX_RANK_TYPES(14, 1)
RM_DEFINE_MATRIX_RANK_TYPES(14, 2)
RM_DEFINE_MATRIX_RANK_TYPES(14, 3)
RM_DEFINE_MATRIX_RANK_TYPES(14, 4)
RM_DEFINE_MATRIX_RANK_TYPES(14, 5)
RM_DEFINE_MATRIX_RANK_TYPES(14, 6)
RM_DEFINE_MATRIX_RANK_TYPES(14, 7)
RM_DEFINE_MATRIX_RANK_TYPES(14, 8)
RM_DEFINE_MATRIX_RANK_TYPES(14, 9)
RM_DEFINE_MATRIX_RANK_TYPES(14, 10)
RM_DEFINE_MATRIX_RANK_TYPES(14, 11)
RM_DEFINE_MATRIX_RANK_TYPES(14, 12)
RM_DEFINE_MATRIX_RANK_TYPES(14, 13)
RM_DEFINE_MATRIX_RANK_TYPES(14, 14)
RM_DEFINE_MATRIX_RANK_TYPES(14, 15)
RM_DEFINE_MATRIX_RANK_TYPES(14, 16)
RM_DEFINE_MATRIX_RANK_TYPES(15, 1)
RM_DEFINE_MATRIX_RANK_TYPES(15, 2)
RM_DEFINE_MATRIX_RANK_TYPES(15, 3)
RM_DEFINE_MATRIX_RANK_TYPES(15, 4)
RM_DEFINE_MATRIX_RANK_TYPES(15, 5)
RM_DEFINE_MATRIX_RANK_TYPES(15, 6)
RM_DEFINE_MATRIX_RANK_TYPES(15, 7)
RM_DEFINE_MATRIX_RANK_TYPES(15, 8)
RM_DEFINE_MATRIX_RANK_TYPES(15, 9)
RM_DEFINE_MATRIX_RANK_TYPES(15, 10)
RM_DEFINE_MATRIX_RANK_TYPES(15, 11)
RM_DEFINE_MATRIX_RANK_TYPES(15, 12)
RM_DEFINE_MATRIX_RANK_TYPES(15, 13)
RM_DEFINE_MATRIX_RANK_TYPES(15, 14)
RM_DEFINE_MATRIX_RANK_TYPES(15, 15)
RM_DEFINE_MATRIX_RANK_TYPES(15, 16)
RM_DEFINE_MATRIX_RANK_TYPES(16, 1)
RM_DEFINE_MATRIX_RANK_TYPES(16, 2)
RM_DEFINE_MATRIX_RANK_TYPES(16, 3)
RM_DEFINE_MATRIX_RANK_TYPES(16, 4)
RM_DEFINE_MATRIX_RANK_TYPES(16, 5)
RM_DEFINE_MATRIX_RANK_TYPES(16, 6)
RM_DEFINE_MATRIX_RANK_TYPES(16, 7)
RM_DEFINE_MATRIX_RANK_TYPES(16, 8)
RM_DEFINE_MATRIX_RANK_TYPES(16, 9)
RM_DEFINE_MATRIX_RANK_TYPES(16, 10)
RM_DEFINE_MATRIX_RANK_TYPES(16, 11)
RM_DEFINE_MATRIX_RANK_TYPES(16, 12)
RM_DEFINE_MATRIX_RANK_TYPES(16, 13)
RM_DEFINE_MATRIX_RANK_TYPES(16, 14)
RM_DEFINE_MATRIX_RANK_TYPES(16, 15)
RM_DEFINE_MATRIX_RANK_TYPES(16, 16)


#undef RM_DEFINE_MATRIX_RANK
#undef RM_DEFINE_MATRIX_RANK_TYPES

#endif // ROBOTMATH_MATRIXRANK_H
