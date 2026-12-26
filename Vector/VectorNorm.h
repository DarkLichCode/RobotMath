#ifndef ROBOTMATH_VECTORNORM_H
#define ROBOTMATH_VECTORNORM_H

#include "VectorTypes.h"
#include "VectorBasic.h"

#include <math.h>

#define RM_DEFINE_VECTOR_LENGTH_SQUARED(T, N, S)    \
static inline T Vector##N##S##_LengthSquared(       \
    Vector##N##S v)                                 \
{                                                   \
    return Vector##N##S##_Dot(v, v);                \
}

#define RM_DEFINE_VECTOR_LENGTH(T, N, S, SQRT)      \
static inline T Vector##N##S##_Length(              \
    Vector##N##S v)                                 \
{                                                   \
    return SQRT(Vector##N##S##_LengthSquared(v));   \
}

#define RM_DEFINE_VECTOR_NORMALIZE(T, N, S)             \
static inline Vector##N##S Vector##N##S##_Normalize(    \
    Vector##N##S v)                                     \
{                                                       \
    T length = Vector##N##S##_Length(v);                \
                                                        \
    if (length == (T)0) {                               \
        return Vector##N##S##_Zero();                   \
    }                                                   \
                                                        \
    return Vector##N##S##_Scale(v, (T)1 / length);      \
}


#define RM_DEFINE_VECTOR_NORM(T, N, S, SQRT) \
    RM_DEFINE_VECTOR_LENGTH_SQUARED(T, N, S) \
    RM_DEFINE_VECTOR_LENGTH(T, N, S, SQRT)   \
    RM_DEFINE_VECTOR_NORMALIZE(T, N, S)

#define RM_DEFINE_VECTOR_NORM_TYPES(N)          \
    RM_DEFINE_VECTOR_NORM(float, N, F, sqrtf)   \
    RM_DEFINE_VECTOR_NORM(double, N, D, sqrt)


RM_DEFINE_VECTOR_NORM_TYPES(2)
RM_DEFINE_VECTOR_NORM_TYPES(3)
RM_DEFINE_VECTOR_NORM_TYPES(4)
RM_DEFINE_VECTOR_NORM_TYPES(5)
RM_DEFINE_VECTOR_NORM_TYPES(6)
RM_DEFINE_VECTOR_NORM_TYPES(7)
RM_DEFINE_VECTOR_NORM_TYPES(8)
RM_DEFINE_VECTOR_NORM_TYPES(9)
RM_DEFINE_VECTOR_NORM_TYPES(10)
RM_DEFINE_VECTOR_NORM_TYPES(11)
RM_DEFINE_VECTOR_NORM_TYPES(12)
RM_DEFINE_VECTOR_NORM_TYPES(13)
RM_DEFINE_VECTOR_NORM_TYPES(14)
RM_DEFINE_VECTOR_NORM_TYPES(15)
RM_DEFINE_VECTOR_NORM_TYPES(16)


#undef RM_DEFINE_VECTOR_LENGTH_SQUARED
#undef RM_DEFINE_VECTOR_LENGTH
#undef RM_DEFINE_VECTOR_NORMALIZE

#undef RM_DEFINE_VECTOR_NORM
#undef RM_DEFINE_VECTOR_NORM_TYPES

#endif // ROBOTMATH_VECTORNORM_H
