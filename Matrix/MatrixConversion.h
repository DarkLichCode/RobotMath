#ifndef ROBOTMATH_MATRIXCONVERSION_H
#define ROBOTMATH_MATRIXCONVERSION_H

#include "MatrixTypes.h"
#include "../Vector/VectorTypes.h"

#define RM_DEFINE_VECTOR_TO_ROW_MATRIX(T, N, S) \
static inline Matrix1x##N##S                    \
Vector##N##S##_ToRowMatrix(Vector##N##S v)      \
{                                               \
    Matrix1x##N##S result;                     \
                                                \
    for (int i = 0; i < N; i++) {               \
        result.data[0][i] = v.data[i];          \
    }                                           \
                                                \
    return result;                              \
}

#define RM_DEFINE_VECTOR_TO_COLUMN_MATRIX(T, N, S) \
static inline Matrix##N##x1##S                     \
Vector##N##S##_ToColumnMatrix(Vector##N##S v)       \
{                                                  \
    Matrix##N##x1##S result;                       \
                                                   \
    for (int i = 0; i < N; i++) {                  \
        result.data[i][0] = v.data[i];             \
    }                                              \
                                                   \
    return result;                                 \
}

#define RM_DEFINE_ROW_MATRIX_TO_VECTOR(T, N, S) \
static inline Vector##N##S                      \
Matrix1x##N##S##_ToVector(Matrix1x##N##S a)      \
{                                               \
    Vector##N##S result;                       \
                                                \
    for (int i = 0; i < N; i++) {               \
        result.data[i] = a.data[0][i];          \
    }                                           \
                                                \
    return result;                              \
}

#define RM_DEFINE_COLUMN_MATRIX_TO_VECTOR(T, N, S) \
static inline Vector##N##S                        \
Matrix##N##x1##S##_ToVector(Matrix##N##x1##S a)    \
{                                                 \
    Vector##N##S result;                         \
                                                  \
    for (int i = 0; i < N; i++) {                 \
        result.data[i] = a.data[i][0];            \
    }                                             \
                                                  \
    return result;                                \
}


#define RM_DEFINE_MATRIX_CONVERSION(T, N, S)      \
    RM_DEFINE_VECTOR_TO_ROW_MATRIX(T, N, S)      \
    RM_DEFINE_VECTOR_TO_COLUMN_MATRIX(T, N, S)   \
    RM_DEFINE_ROW_MATRIX_TO_VECTOR(T, N, S)      \
    RM_DEFINE_COLUMN_MATRIX_TO_VECTOR(T, N, S)

#define RM_DEFINE_MATRIX_CONVERSION_TYPES(N) \
    RM_DEFINE_MATRIX_CONVERSION(float, N, F) \
    RM_DEFINE_MATRIX_CONVERSION(double, N, D)

RM_DEFINE_MATRIX_CONVERSION_TYPES(2)
RM_DEFINE_MATRIX_CONVERSION_TYPES(3)
RM_DEFINE_MATRIX_CONVERSION_TYPES(4)
RM_DEFINE_MATRIX_CONVERSION_TYPES(5)
RM_DEFINE_MATRIX_CONVERSION_TYPES(6)
RM_DEFINE_MATRIX_CONVERSION_TYPES(7)
RM_DEFINE_MATRIX_CONVERSION_TYPES(8)
RM_DEFINE_MATRIX_CONVERSION_TYPES(9)
RM_DEFINE_MATRIX_CONVERSION_TYPES(10)
RM_DEFINE_MATRIX_CONVERSION_TYPES(11)
RM_DEFINE_MATRIX_CONVERSION_TYPES(12)
RM_DEFINE_MATRIX_CONVERSION_TYPES(13)
RM_DEFINE_MATRIX_CONVERSION_TYPES(14)
RM_DEFINE_MATRIX_CONVERSION_TYPES(15)
RM_DEFINE_MATRIX_CONVERSION_TYPES(16)


#undef RM_DEFINE_VECTOR_TO_ROW_MATRIX
#undef RM_DEFINE_VECTOR_TO_COLUMN_MATRIX
#undef RM_DEFINE_ROW_MATRIX_TO_VECTOR
#undef RM_DEFINE_COLUMN_MATRIX_TO_VECTOR

#undef RM_DEFINE_MATRIX_CONVERSION
#undef RM_DEFINE_MATRIX_CONVERSION_TYPES

#endif // ROBOTMATH_MATRIXCONVERSION_H
