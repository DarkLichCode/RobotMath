#ifndef ROBOTMATH_MATRIXTRACE_H
#define ROBOTMATH_MATRIXTRACE_H

#include "MatrixTypes.h"

#define RM_DEFINE_MATRIX_TRACE(T, N, S)          \
static inline T                                  \
Matrix##N##x##N##S##_Trace(Matrix##N##x##N##S a) \
{                                                 \
    T result = (T)0;                             \
                                                  \
    for (int i = 0; i < N; i++) {                 \
        result += a.data[i][i];                   \
    }                                             \
                                                  \
    return result;                                \
}

#define RM_DEFINE_MATRIX_TRACE_TYPES(N) \
    RM_DEFINE_MATRIX_TRACE(float, N, F) \
    RM_DEFINE_MATRIX_TRACE(double, N, D)

RM_DEFINE_MATRIX_TRACE_TYPES(1)
RM_DEFINE_MATRIX_TRACE_TYPES(2)
RM_DEFINE_MATRIX_TRACE_TYPES(3)
RM_DEFINE_MATRIX_TRACE_TYPES(4)
RM_DEFINE_MATRIX_TRACE_TYPES(5)
RM_DEFINE_MATRIX_TRACE_TYPES(6)
RM_DEFINE_MATRIX_TRACE_TYPES(7)
RM_DEFINE_MATRIX_TRACE_TYPES(8)
RM_DEFINE_MATRIX_TRACE_TYPES(9)
RM_DEFINE_MATRIX_TRACE_TYPES(10)
RM_DEFINE_MATRIX_TRACE_TYPES(11)
RM_DEFINE_MATRIX_TRACE_TYPES(12)
RM_DEFINE_MATRIX_TRACE_TYPES(13)
RM_DEFINE_MATRIX_TRACE_TYPES(14)
RM_DEFINE_MATRIX_TRACE_TYPES(15)
RM_DEFINE_MATRIX_TRACE_TYPES(16)

#undef RM_DEFINE_MATRIX_TRACE
#undef RM_DEFINE_MATRIX_TRACE_TYPES

#endif // ROBOTMATH_MATRIXTRACE_H
