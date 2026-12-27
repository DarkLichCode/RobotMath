#ifndef ROBOTMATH_MATRIXINVERSE_H
#define ROBOTMATH_MATRIXINVERSE_H

#include <stdbool.h>
#include <stddef.h>
#include <float.h>
#include <math.h>

#include "MatrixTypes.h"
#include "MatrixIdentity.h"

#define RM_DEFINE_MATRIX_INVERSE(T, N, S, ABS, EPS) \
static inline bool                                 \
Matrix##N##x##N##S##_Inverse(                      \
    Matrix##N##x##N##S a,                          \
    Matrix##N##x##N##S *result)                    \
{                                                   \
    if (result == NULL) {                          \
        return false;                              \
    }                                               \
                                                    \
    Matrix##N##x##N##S inv =                       \
        Matrix##N##x##N##S##_Identity();            \
                                                    \
    T scale = (T)0;                                \
                                                    \
    for (int i = 0; i < N; i++) {                   \
        for (int j = 0; j < N; j++) {               \
            T value = ABS(a.data[i][j]);            \
                                                    \
            if (!isfinite(value)) {                \
                return false;                      \
            }                                       \
                                                    \
            if (value > scale) {                   \
                scale = value;                     \
            }                                       \
        }                                           \
    }                                               \
                                                    \
    if (scale == (T)0) {                           \
        return false;                              \
    }                                               \
                                                    \
    T tolerance = (T)(EPS) * (T)N;                 \
                                                    \
    for (int i = 0; i < N; i++) {                   \
                                                    \
        int pivot = i;                             \
        T max = ABS(a.data[i][i]);                 \
                                                    \
        for (int j = i + 1; j < N; j++) {           \
            T value = ABS(a.data[j][i]);            \
                                                    \
            if (value > max) {                     \
                max = value;                       \
                pivot = j;                         \
            }                                       \
        }                                           \
                                                    \
        if (max == (T)0 ||                         \
            max / scale <= tolerance) {            \
            return false;                          \
        }                                           \
                                                    \
        if (pivot != i) {                          \
            for (int j = 0; j < N; j++) {           \
                T temp = a.data[i][j];             \
                a.data[i][j] = a.data[pivot][j];   \
                a.data[pivot][j] = temp;           \
                                                    \
                temp = inv.data[i][j];             \
                inv.data[i][j] = inv.data[pivot][j];\
                inv.data[pivot][j] = temp;         \
            }                                       \
        }                                           \
                                                    \
        T diagonal = a.data[i][i];                 \
                                                    \
        for (int j = 0; j < N; j++) {               \
            a.data[i][j] /= diagonal;              \
            inv.data[i][j] /= diagonal;            \
                                                    \
            if (!isfinite(a.data[i][j]) ||          \
                !isfinite(inv.data[i][j])) {        \
                return false;                       \
            }                                       \
        }                                           \
                                                    \
        a.data[i][i] = (T)1;                       \
                                                    \
        for (int j = 0; j < N; j++) {               \
                                                    \
            if (j == i) {                          \
                continue;                          \
            }                                       \
                                                    \
            T factor = a.data[j][i];               \
                                                    \
            if (factor == (T)0) {                  \
                continue;                          \
            }                                       \
                                                    \
            for (int k = 0; k < N; k++) {           \
                a.data[j][k] -=                    \
                    factor * a.data[i][k];         \
                                                    \
                inv.data[j][k] -=                  \
                    factor * inv.data[i][k];       \
                                                        \
                if (!isfinite(a.data[j][k]) ||          \
                    !isfinite(inv.data[j][k])) {    \
                    return false;                       \
                }                                   \
            }                                       \
                                                    \
            a.data[j][i] = (T)0;                   \
        }                                           \
    }                                               \
                                                    \
    for (int i = 0; i < N; i++) {                   \
        for (int j = 0; j < N; j++) {               \
            if (!isfinite(inv.data[i][j])) {        \
                return false;                      \
            }                                       \
        }                                           \
    }                                               \
                                                    \
    *result = inv;                                 \
                                                    \
    return true;                                   \
}

#define RM_DEFINE_MATRIX_INVERSE_TYPES(N) \
    RM_DEFINE_MATRIX_INVERSE(             \
        float, N, F, fabsf, FLT_EPSILON)  \
    RM_DEFINE_MATRIX_INVERSE(             \
        double, N, D, fabs, DBL_EPSILON)

RM_DEFINE_MATRIX_INVERSE_TYPES(1)
RM_DEFINE_MATRIX_INVERSE_TYPES(2)
RM_DEFINE_MATRIX_INVERSE_TYPES(3)
RM_DEFINE_MATRIX_INVERSE_TYPES(4)
RM_DEFINE_MATRIX_INVERSE_TYPES(5)
RM_DEFINE_MATRIX_INVERSE_TYPES(6)
RM_DEFINE_MATRIX_INVERSE_TYPES(7)
RM_DEFINE_MATRIX_INVERSE_TYPES(8)
RM_DEFINE_MATRIX_INVERSE_TYPES(9)
RM_DEFINE_MATRIX_INVERSE_TYPES(10)
RM_DEFINE_MATRIX_INVERSE_TYPES(11)
RM_DEFINE_MATRIX_INVERSE_TYPES(12)
RM_DEFINE_MATRIX_INVERSE_TYPES(13)
RM_DEFINE_MATRIX_INVERSE_TYPES(14)
RM_DEFINE_MATRIX_INVERSE_TYPES(15)
RM_DEFINE_MATRIX_INVERSE_TYPES(16)

#undef RM_DEFINE_MATRIX_INVERSE
#undef RM_DEFINE_MATRIX_INVERSE_TYPES

#endif // ROBOTMATH_MATRIXINVERSE_H
