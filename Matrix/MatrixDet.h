#ifndef ROBOTMATH_MATRIXDET_H
#define ROBOTMATH_MATRIXDET_H

#include "MatrixTypes.h"

#define RM_DEFINE_MATRIX_DET(T, N, S)             \
static inline T                                   \
Matrix##N##x##N##S##_Det(Matrix##N##x##N##S a)   \
{                                                 \
    T det = (T)1;                                \
    int sign = 1;                                \
                                                  \
    for (int i = 0; i < N; i++) {                 \
                                                  \
        int pivot = i;                           \
        T max = a.data[i][i];                    \
        max = max < (T)0 ? -max : max;           \
                                                  \
        for (int j = i + 1; j < N; j++) {         \
            T value = a.data[j][i];              \
            value = value < (T)0 ? -value : value;\
                                                  \
            if (value > max) {                   \
                max = value;                     \
                pivot = j;                       \
            }                                     \
        }                                         \
                                                  \
        if (max == (T)0) {                       \
            return (T)0;                         \
        }                                         \
                                                  \
        if (pivot != i) {                        \
            for (int j = 0; j < N; j++) {         \
                T temp = a.data[i][j];           \
                a.data[i][j] = a.data[pivot][j]; \
                a.data[pivot][j] = temp;         \
            }                                     \
            sign = -sign;                        \
        }                                         \
                                                  \
        T diagonal = a.data[i][i];               \
        det *= diagonal;                        \
                                                  \
        for (int j = i + 1; j < N; j++) {         \
            T factor = a.data[j][i] / diagonal;  \
            a.data[j][i] = (T)0;                 \
                                                  \
            for (int k = i + 1; k < N; k++) {     \
                a.data[j][k] -=                  \
                    factor * a.data[i][k];       \
            }                                     \
        }                                         \
    }                                             \
                                                  \
    return sign < 0 ? -det : det;                \
}


#define RM_DEFINE_MATRIX_DET_TYPES(N) \
    RM_DEFINE_MATRIX_DET(float, N, F) \
    RM_DEFINE_MATRIX_DET(double, N, D)


RM_DEFINE_MATRIX_DET_TYPES(1)
RM_DEFINE_MATRIX_DET_TYPES(2)
RM_DEFINE_MATRIX_DET_TYPES(3)
RM_DEFINE_MATRIX_DET_TYPES(4)
RM_DEFINE_MATRIX_DET_TYPES(5)
RM_DEFINE_MATRIX_DET_TYPES(6)
RM_DEFINE_MATRIX_DET_TYPES(7)
RM_DEFINE_MATRIX_DET_TYPES(8)
RM_DEFINE_MATRIX_DET_TYPES(9)
RM_DEFINE_MATRIX_DET_TYPES(10)
RM_DEFINE_MATRIX_DET_TYPES(11)
RM_DEFINE_MATRIX_DET_TYPES(12)
RM_DEFINE_MATRIX_DET_TYPES(13)
RM_DEFINE_MATRIX_DET_TYPES(14)
RM_DEFINE_MATRIX_DET_TYPES(15)
RM_DEFINE_MATRIX_DET_TYPES(16)


#undef RM_DEFINE_MATRIX_DET
#undef RM_DEFINE_MATRIX_DET_TYPES

#endif // ROBOTMATH_MATRIXDET_H
