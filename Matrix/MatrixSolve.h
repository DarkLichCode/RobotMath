#ifndef ROBOTMATH_MATRIXSOLVE_H
#define ROBOTMATH_MATRIXSOLVE_H

#include <stdbool.h>
#include <stddef.h>
#include <float.h>
#include <math.h>

#include "MatrixTypes.h"

#define RM_DEFINE_MATRIX_SOLVE(T, N, M, S, ABS, EPS) \
static inline bool                                   \
Matrix##N##x##N##S##_Solve_##N##x##M##S(             \
    Matrix##N##x##N##S a,                            \
    Matrix##N##x##M##S b,                            \
    Matrix##N##x##M##S *result)                      \
{                                                     \
    if (result == NULL) {                            \
        return false;                                \
    }                                                 \
                                                      \
    T scale = (T)0;                                  \
                                                      \
    for (int i = 0; i < N; i++) {                     \
        for (int j = 0; j < N; j++) {                 \
            T value = ABS(a.data[i][j]);              \
                                                      \
            if (!isfinite(value)) {                  \
                return false;                        \
            }                                         \
                                                      \
            if (value > scale) {                     \
                scale = value;                       \
            }                                         \
        }                                             \
                                                      \
        for (int j = 0; j < M; j++) {                 \
            if (!isfinite(b.data[i][j])) {            \
                return false;                        \
            }                                         \
        }                                             \
    }                                                 \
                                                      \
    if (scale == (T)0) {                              \
        return false;                                \
    }                                                 \
                                                      \
    T tolerance = (T)(EPS) * (T)N;                   \
                                                      \
    /* Forward elimination */                        \
    for (int i = 0; i < N; i++) {                     \
        int pivot = i;                               \
        T max = ABS(a.data[i][i]);                    \
                                                      \
        for (int j = i + 1; j < N; j++) {             \
            T value = ABS(a.data[j][i]);              \
                                                      \
            if (value > max) {                       \
                max = value;                         \
                pivot = j;                           \
            }                                         \
        }                                             \
                                                      \
        if (max == (T)0 ||                           \
            max / scale <= tolerance) {              \
            return false;                            \
        }                                             \
                                                      \
        /* Swap rows */                               \
        if (pivot != i) {                            \
            for (int j = 0; j < N; j++) {             \
                T temp = a.data[i][j];               \
                a.data[i][j] = a.data[pivot][j];     \
                a.data[pivot][j] = temp;             \
            }                                         \
                                                      \
            for (int j = 0; j < M; j++) {             \
                T temp = b.data[i][j];               \
                b.data[i][j] = b.data[pivot][j];     \
                b.data[pivot][j] = temp;             \
            }                                         \
        }                                             \
                                                      \
        T diagonal = a.data[i][i];                   \
                                                      \
        for (int j = i + 1; j < N; j++) {             \
            T factor = a.data[j][i] / diagonal;      \
            a.data[j][i] = (T)0;                     \
                                                      \
            if (factor == (T)0) {                    \
                continue;                            \
            }                                         \
                                                      \
            for (int k = i + 1; k < N; k++) {         \
                a.data[j][k] -=                      \
                    factor * a.data[i][k];           \
                                                      \
                if (!isfinite(a.data[j][k])) {       \
                    return false;                    \
                }                                     \
            }                                         \
                                                      \
            for (int k = 0; k < M; k++) {             \
                b.data[j][k] -=                      \
                    factor * b.data[i][k];           \
                                                      \
                if (!isfinite(b.data[j][k])) {       \
                    return false;                    \
                }                                     \
            }                                         \
        }                                             \
    }                                                 \
                                                      \
    /* Back substitution */                          \
    for (int i = N - 1; i >= 0; i--) {                \
        for (int j = 0; j < M; j++) {                 \
            T sum = b.data[i][j];                    \
                                                      \
            for (int k = i + 1; k < N; k++) {         \
                sum -= a.data[i][k] * b.data[k][j];  \
            }                                         \
                                                      \
            b.data[i][j] = sum / a.data[i][i];       \
                                                      \
            if (!isfinite(b.data[i][j])) {            \
                return false;                        \
            }                                         \
        }                                             \
    }                                                 \
                                                      \
    *result = b;                                     \
                                                      \
    return true;                                     \
}

#define RM_DEFINE_MATRIX_SOLVE_TYPES(N, M) \
    RM_DEFINE_MATRIX_SOLVE(                \
        float, N, M, F, fabsf, FLT_EPSILON) \
    RM_DEFINE_MATRIX_SOLVE(                \
        double, N, M, D, fabs, DBL_EPSILON)

RM_DEFINE_MATRIX_SOLVE_TYPES(1, 1)
RM_DEFINE_MATRIX_SOLVE_TYPES(1, 2)
RM_DEFINE_MATRIX_SOLVE_TYPES(1, 3)
RM_DEFINE_MATRIX_SOLVE_TYPES(1, 4)
RM_DEFINE_MATRIX_SOLVE_TYPES(1, 5)
RM_DEFINE_MATRIX_SOLVE_TYPES(1, 6)
RM_DEFINE_MATRIX_SOLVE_TYPES(1, 7)
RM_DEFINE_MATRIX_SOLVE_TYPES(1, 8)
RM_DEFINE_MATRIX_SOLVE_TYPES(1, 9)
RM_DEFINE_MATRIX_SOLVE_TYPES(1, 10)
RM_DEFINE_MATRIX_SOLVE_TYPES(1, 11)
RM_DEFINE_MATRIX_SOLVE_TYPES(1, 12)
RM_DEFINE_MATRIX_SOLVE_TYPES(1, 13)
RM_DEFINE_MATRIX_SOLVE_TYPES(1, 14)
RM_DEFINE_MATRIX_SOLVE_TYPES(1, 15)
RM_DEFINE_MATRIX_SOLVE_TYPES(1, 16)
RM_DEFINE_MATRIX_SOLVE_TYPES(2, 1)
RM_DEFINE_MATRIX_SOLVE_TYPES(2, 2)
RM_DEFINE_MATRIX_SOLVE_TYPES(2, 3)
RM_DEFINE_MATRIX_SOLVE_TYPES(2, 4)
RM_DEFINE_MATRIX_SOLVE_TYPES(2, 5)
RM_DEFINE_MATRIX_SOLVE_TYPES(2, 6)
RM_DEFINE_MATRIX_SOLVE_TYPES(2, 7)
RM_DEFINE_MATRIX_SOLVE_TYPES(2, 8)
RM_DEFINE_MATRIX_SOLVE_TYPES(2, 9)
RM_DEFINE_MATRIX_SOLVE_TYPES(2, 10)
RM_DEFINE_MATRIX_SOLVE_TYPES(2, 11)
RM_DEFINE_MATRIX_SOLVE_TYPES(2, 12)
RM_DEFINE_MATRIX_SOLVE_TYPES(2, 13)
RM_DEFINE_MATRIX_SOLVE_TYPES(2, 14)
RM_DEFINE_MATRIX_SOLVE_TYPES(2, 15)
RM_DEFINE_MATRIX_SOLVE_TYPES(2, 16)
RM_DEFINE_MATRIX_SOLVE_TYPES(3, 1)
RM_DEFINE_MATRIX_SOLVE_TYPES(3, 2)
RM_DEFINE_MATRIX_SOLVE_TYPES(3, 3)
RM_DEFINE_MATRIX_SOLVE_TYPES(3, 4)
RM_DEFINE_MATRIX_SOLVE_TYPES(3, 5)
RM_DEFINE_MATRIX_SOLVE_TYPES(3, 6)
RM_DEFINE_MATRIX_SOLVE_TYPES(3, 7)
RM_DEFINE_MATRIX_SOLVE_TYPES(3, 8)
RM_DEFINE_MATRIX_SOLVE_TYPES(3, 9)
RM_DEFINE_MATRIX_SOLVE_TYPES(3, 10)
RM_DEFINE_MATRIX_SOLVE_TYPES(3, 11)
RM_DEFINE_MATRIX_SOLVE_TYPES(3, 12)
RM_DEFINE_MATRIX_SOLVE_TYPES(3, 13)
RM_DEFINE_MATRIX_SOLVE_TYPES(3, 14)
RM_DEFINE_MATRIX_SOLVE_TYPES(3, 15)
RM_DEFINE_MATRIX_SOLVE_TYPES(3, 16)
RM_DEFINE_MATRIX_SOLVE_TYPES(4, 1)
RM_DEFINE_MATRIX_SOLVE_TYPES(4, 2)
RM_DEFINE_MATRIX_SOLVE_TYPES(4, 3)
RM_DEFINE_MATRIX_SOLVE_TYPES(4, 4)
RM_DEFINE_MATRIX_SOLVE_TYPES(4, 5)
RM_DEFINE_MATRIX_SOLVE_TYPES(4, 6)
RM_DEFINE_MATRIX_SOLVE_TYPES(4, 7)
RM_DEFINE_MATRIX_SOLVE_TYPES(4, 8)
RM_DEFINE_MATRIX_SOLVE_TYPES(4, 9)
RM_DEFINE_MATRIX_SOLVE_TYPES(4, 10)
RM_DEFINE_MATRIX_SOLVE_TYPES(4, 11)
RM_DEFINE_MATRIX_SOLVE_TYPES(4, 12)
RM_DEFINE_MATRIX_SOLVE_TYPES(4, 13)
RM_DEFINE_MATRIX_SOLVE_TYPES(4, 14)
RM_DEFINE_MATRIX_SOLVE_TYPES(4, 15)
RM_DEFINE_MATRIX_SOLVE_TYPES(4, 16)
RM_DEFINE_MATRIX_SOLVE_TYPES(5, 1)
RM_DEFINE_MATRIX_SOLVE_TYPES(5, 2)
RM_DEFINE_MATRIX_SOLVE_TYPES(5, 3)
RM_DEFINE_MATRIX_SOLVE_TYPES(5, 4)
RM_DEFINE_MATRIX_SOLVE_TYPES(5, 5)
RM_DEFINE_MATRIX_SOLVE_TYPES(5, 6)
RM_DEFINE_MATRIX_SOLVE_TYPES(5, 7)
RM_DEFINE_MATRIX_SOLVE_TYPES(5, 8)
RM_DEFINE_MATRIX_SOLVE_TYPES(5, 9)
RM_DEFINE_MATRIX_SOLVE_TYPES(5, 10)
RM_DEFINE_MATRIX_SOLVE_TYPES(5, 11)
RM_DEFINE_MATRIX_SOLVE_TYPES(5, 12)
RM_DEFINE_MATRIX_SOLVE_TYPES(5, 13)
RM_DEFINE_MATRIX_SOLVE_TYPES(5, 14)
RM_DEFINE_MATRIX_SOLVE_TYPES(5, 15)
RM_DEFINE_MATRIX_SOLVE_TYPES(5, 16)
RM_DEFINE_MATRIX_SOLVE_TYPES(6, 1)
RM_DEFINE_MATRIX_SOLVE_TYPES(6, 2)
RM_DEFINE_MATRIX_SOLVE_TYPES(6, 3)
RM_DEFINE_MATRIX_SOLVE_TYPES(6, 4)
RM_DEFINE_MATRIX_SOLVE_TYPES(6, 5)
RM_DEFINE_MATRIX_SOLVE_TYPES(6, 6)
RM_DEFINE_MATRIX_SOLVE_TYPES(6, 7)
RM_DEFINE_MATRIX_SOLVE_TYPES(6, 8)
RM_DEFINE_MATRIX_SOLVE_TYPES(6, 9)
RM_DEFINE_MATRIX_SOLVE_TYPES(6, 10)
RM_DEFINE_MATRIX_SOLVE_TYPES(6, 11)
RM_DEFINE_MATRIX_SOLVE_TYPES(6, 12)
RM_DEFINE_MATRIX_SOLVE_TYPES(6, 13)
RM_DEFINE_MATRIX_SOLVE_TYPES(6, 14)
RM_DEFINE_MATRIX_SOLVE_TYPES(6, 15)
RM_DEFINE_MATRIX_SOLVE_TYPES(6, 16)
RM_DEFINE_MATRIX_SOLVE_TYPES(7, 1)
RM_DEFINE_MATRIX_SOLVE_TYPES(7, 2)
RM_DEFINE_MATRIX_SOLVE_TYPES(7, 3)
RM_DEFINE_MATRIX_SOLVE_TYPES(7, 4)
RM_DEFINE_MATRIX_SOLVE_TYPES(7, 5)
RM_DEFINE_MATRIX_SOLVE_TYPES(7, 6)
RM_DEFINE_MATRIX_SOLVE_TYPES(7, 7)
RM_DEFINE_MATRIX_SOLVE_TYPES(7, 8)
RM_DEFINE_MATRIX_SOLVE_TYPES(7, 9)
RM_DEFINE_MATRIX_SOLVE_TYPES(7, 10)
RM_DEFINE_MATRIX_SOLVE_TYPES(7, 11)
RM_DEFINE_MATRIX_SOLVE_TYPES(7, 12)
RM_DEFINE_MATRIX_SOLVE_TYPES(7, 13)
RM_DEFINE_MATRIX_SOLVE_TYPES(7, 14)
RM_DEFINE_MATRIX_SOLVE_TYPES(7, 15)
RM_DEFINE_MATRIX_SOLVE_TYPES(7, 16)
RM_DEFINE_MATRIX_SOLVE_TYPES(8, 1)
RM_DEFINE_MATRIX_SOLVE_TYPES(8, 2)
RM_DEFINE_MATRIX_SOLVE_TYPES(8, 3)
RM_DEFINE_MATRIX_SOLVE_TYPES(8, 4)
RM_DEFINE_MATRIX_SOLVE_TYPES(8, 5)
RM_DEFINE_MATRIX_SOLVE_TYPES(8, 6)
RM_DEFINE_MATRIX_SOLVE_TYPES(8, 7)
RM_DEFINE_MATRIX_SOLVE_TYPES(8, 8)
RM_DEFINE_MATRIX_SOLVE_TYPES(8, 9)
RM_DEFINE_MATRIX_SOLVE_TYPES(8, 10)
RM_DEFINE_MATRIX_SOLVE_TYPES(8, 11)
RM_DEFINE_MATRIX_SOLVE_TYPES(8, 12)
RM_DEFINE_MATRIX_SOLVE_TYPES(8, 13)
RM_DEFINE_MATRIX_SOLVE_TYPES(8, 14)
RM_DEFINE_MATRIX_SOLVE_TYPES(8, 15)
RM_DEFINE_MATRIX_SOLVE_TYPES(8, 16)
RM_DEFINE_MATRIX_SOLVE_TYPES(9, 1)
RM_DEFINE_MATRIX_SOLVE_TYPES(9, 2)
RM_DEFINE_MATRIX_SOLVE_TYPES(9, 3)
RM_DEFINE_MATRIX_SOLVE_TYPES(9, 4)
RM_DEFINE_MATRIX_SOLVE_TYPES(9, 5)
RM_DEFINE_MATRIX_SOLVE_TYPES(9, 6)
RM_DEFINE_MATRIX_SOLVE_TYPES(9, 7)
RM_DEFINE_MATRIX_SOLVE_TYPES(9, 8)
RM_DEFINE_MATRIX_SOLVE_TYPES(9, 9)
RM_DEFINE_MATRIX_SOLVE_TYPES(9, 10)
RM_DEFINE_MATRIX_SOLVE_TYPES(9, 11)
RM_DEFINE_MATRIX_SOLVE_TYPES(9, 12)
RM_DEFINE_MATRIX_SOLVE_TYPES(9, 13)
RM_DEFINE_MATRIX_SOLVE_TYPES(9, 14)
RM_DEFINE_MATRIX_SOLVE_TYPES(9, 15)
RM_DEFINE_MATRIX_SOLVE_TYPES(9, 16)
RM_DEFINE_MATRIX_SOLVE_TYPES(10, 1)
RM_DEFINE_MATRIX_SOLVE_TYPES(10, 2)
RM_DEFINE_MATRIX_SOLVE_TYPES(10, 3)
RM_DEFINE_MATRIX_SOLVE_TYPES(10, 4)
RM_DEFINE_MATRIX_SOLVE_TYPES(10, 5)
RM_DEFINE_MATRIX_SOLVE_TYPES(10, 6)
RM_DEFINE_MATRIX_SOLVE_TYPES(10, 7)
RM_DEFINE_MATRIX_SOLVE_TYPES(10, 8)
RM_DEFINE_MATRIX_SOLVE_TYPES(10, 9)
RM_DEFINE_MATRIX_SOLVE_TYPES(10, 10)
RM_DEFINE_MATRIX_SOLVE_TYPES(10, 11)
RM_DEFINE_MATRIX_SOLVE_TYPES(10, 12)
RM_DEFINE_MATRIX_SOLVE_TYPES(10, 13)
RM_DEFINE_MATRIX_SOLVE_TYPES(10, 14)
RM_DEFINE_MATRIX_SOLVE_TYPES(10, 15)
RM_DEFINE_MATRIX_SOLVE_TYPES(10, 16)
RM_DEFINE_MATRIX_SOLVE_TYPES(11, 1)
RM_DEFINE_MATRIX_SOLVE_TYPES(11, 2)
RM_DEFINE_MATRIX_SOLVE_TYPES(11, 3)
RM_DEFINE_MATRIX_SOLVE_TYPES(11, 4)
RM_DEFINE_MATRIX_SOLVE_TYPES(11, 5)
RM_DEFINE_MATRIX_SOLVE_TYPES(11, 6)
RM_DEFINE_MATRIX_SOLVE_TYPES(11, 7)
RM_DEFINE_MATRIX_SOLVE_TYPES(11, 8)
RM_DEFINE_MATRIX_SOLVE_TYPES(11, 9)
RM_DEFINE_MATRIX_SOLVE_TYPES(11, 10)
RM_DEFINE_MATRIX_SOLVE_TYPES(11, 11)
RM_DEFINE_MATRIX_SOLVE_TYPES(11, 12)
RM_DEFINE_MATRIX_SOLVE_TYPES(11, 13)
RM_DEFINE_MATRIX_SOLVE_TYPES(11, 14)
RM_DEFINE_MATRIX_SOLVE_TYPES(11, 15)
RM_DEFINE_MATRIX_SOLVE_TYPES(11, 16)
RM_DEFINE_MATRIX_SOLVE_TYPES(12, 1)
RM_DEFINE_MATRIX_SOLVE_TYPES(12, 2)
RM_DEFINE_MATRIX_SOLVE_TYPES(12, 3)
RM_DEFINE_MATRIX_SOLVE_TYPES(12, 4)
RM_DEFINE_MATRIX_SOLVE_TYPES(12, 5)
RM_DEFINE_MATRIX_SOLVE_TYPES(12, 6)
RM_DEFINE_MATRIX_SOLVE_TYPES(12, 7)
RM_DEFINE_MATRIX_SOLVE_TYPES(12, 8)
RM_DEFINE_MATRIX_SOLVE_TYPES(12, 9)
RM_DEFINE_MATRIX_SOLVE_TYPES(12, 10)
RM_DEFINE_MATRIX_SOLVE_TYPES(12, 11)
RM_DEFINE_MATRIX_SOLVE_TYPES(12, 12)
RM_DEFINE_MATRIX_SOLVE_TYPES(12, 13)
RM_DEFINE_MATRIX_SOLVE_TYPES(12, 14)
RM_DEFINE_MATRIX_SOLVE_TYPES(12, 15)
RM_DEFINE_MATRIX_SOLVE_TYPES(12, 16)
RM_DEFINE_MATRIX_SOLVE_TYPES(13, 1)
RM_DEFINE_MATRIX_SOLVE_TYPES(13, 2)
RM_DEFINE_MATRIX_SOLVE_TYPES(13, 3)
RM_DEFINE_MATRIX_SOLVE_TYPES(13, 4)
RM_DEFINE_MATRIX_SOLVE_TYPES(13, 5)
RM_DEFINE_MATRIX_SOLVE_TYPES(13, 6)
RM_DEFINE_MATRIX_SOLVE_TYPES(13, 7)
RM_DEFINE_MATRIX_SOLVE_TYPES(13, 8)
RM_DEFINE_MATRIX_SOLVE_TYPES(13, 9)
RM_DEFINE_MATRIX_SOLVE_TYPES(13, 10)
RM_DEFINE_MATRIX_SOLVE_TYPES(13, 11)
RM_DEFINE_MATRIX_SOLVE_TYPES(13, 12)
RM_DEFINE_MATRIX_SOLVE_TYPES(13, 13)
RM_DEFINE_MATRIX_SOLVE_TYPES(13, 14)
RM_DEFINE_MATRIX_SOLVE_TYPES(13, 15)
RM_DEFINE_MATRIX_SOLVE_TYPES(13, 16)
RM_DEFINE_MATRIX_SOLVE_TYPES(14, 1)
RM_DEFINE_MATRIX_SOLVE_TYPES(14, 2)
RM_DEFINE_MATRIX_SOLVE_TYPES(14, 3)
RM_DEFINE_MATRIX_SOLVE_TYPES(14, 4)
RM_DEFINE_MATRIX_SOLVE_TYPES(14, 5)
RM_DEFINE_MATRIX_SOLVE_TYPES(14, 6)
RM_DEFINE_MATRIX_SOLVE_TYPES(14, 7)
RM_DEFINE_MATRIX_SOLVE_TYPES(14, 8)
RM_DEFINE_MATRIX_SOLVE_TYPES(14, 9)
RM_DEFINE_MATRIX_SOLVE_TYPES(14, 10)
RM_DEFINE_MATRIX_SOLVE_TYPES(14, 11)
RM_DEFINE_MATRIX_SOLVE_TYPES(14, 12)
RM_DEFINE_MATRIX_SOLVE_TYPES(14, 13)
RM_DEFINE_MATRIX_SOLVE_TYPES(14, 14)
RM_DEFINE_MATRIX_SOLVE_TYPES(14, 15)
RM_DEFINE_MATRIX_SOLVE_TYPES(14, 16)
RM_DEFINE_MATRIX_SOLVE_TYPES(15, 1)
RM_DEFINE_MATRIX_SOLVE_TYPES(15, 2)
RM_DEFINE_MATRIX_SOLVE_TYPES(15, 3)
RM_DEFINE_MATRIX_SOLVE_TYPES(15, 4)
RM_DEFINE_MATRIX_SOLVE_TYPES(15, 5)
RM_DEFINE_MATRIX_SOLVE_TYPES(15, 6)
RM_DEFINE_MATRIX_SOLVE_TYPES(15, 7)
RM_DEFINE_MATRIX_SOLVE_TYPES(15, 8)
RM_DEFINE_MATRIX_SOLVE_TYPES(15, 9)
RM_DEFINE_MATRIX_SOLVE_TYPES(15, 10)
RM_DEFINE_MATRIX_SOLVE_TYPES(15, 11)
RM_DEFINE_MATRIX_SOLVE_TYPES(15, 12)
RM_DEFINE_MATRIX_SOLVE_TYPES(15, 13)
RM_DEFINE_MATRIX_SOLVE_TYPES(15, 14)
RM_DEFINE_MATRIX_SOLVE_TYPES(15, 15)
RM_DEFINE_MATRIX_SOLVE_TYPES(15, 16)
RM_DEFINE_MATRIX_SOLVE_TYPES(16, 1)
RM_DEFINE_MATRIX_SOLVE_TYPES(16, 2)
RM_DEFINE_MATRIX_SOLVE_TYPES(16, 3)
RM_DEFINE_MATRIX_SOLVE_TYPES(16, 4)
RM_DEFINE_MATRIX_SOLVE_TYPES(16, 5)
RM_DEFINE_MATRIX_SOLVE_TYPES(16, 6)
RM_DEFINE_MATRIX_SOLVE_TYPES(16, 7)
RM_DEFINE_MATRIX_SOLVE_TYPES(16, 8)
RM_DEFINE_MATRIX_SOLVE_TYPES(16, 9)
RM_DEFINE_MATRIX_SOLVE_TYPES(16, 10)
RM_DEFINE_MATRIX_SOLVE_TYPES(16, 11)
RM_DEFINE_MATRIX_SOLVE_TYPES(16, 12)
RM_DEFINE_MATRIX_SOLVE_TYPES(16, 13)
RM_DEFINE_MATRIX_SOLVE_TYPES(16, 14)
RM_DEFINE_MATRIX_SOLVE_TYPES(16, 15)
RM_DEFINE_MATRIX_SOLVE_TYPES(16, 16)


#undef RM_DEFINE_MATRIX_SOLVE
#undef RM_DEFINE_MATRIX_SOLVE_TYPES

#endif // ROBOTMATH_MATRIXSOLVE_H
