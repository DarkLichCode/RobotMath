#ifndef ROBOTMATH_VECTORBASIC_H
#define ROBOTMATH_VECTORBASIC_H

#include "VectorTypes.h"

#define RM_DEFINE_VECTOR_ZERO(T, N, S)					\
static inline Vector##N##S Vector##N##S##_Zero(void)	\
{														\
    Vector##N##S result = {0};							\
														\
    return result;										\
}

#define RM_DEFINE_VECTOR_ADD(T, N, S)                   \
static inline Vector##N##S Vector##N##S##_Add(          \
    Vector##N##S a,                                     \
    Vector##N##S b)                                     \
{                                                       \
    Vector##N##S result;                                \
                                                        \
    for (int i = 0; i < N; i++) {                       \
        result.data[i] = a.data[i] + b.data[i];         \
    }                                                   \
                                                        \
    return result;                                      \
}

#define RM_DEFINE_VECTOR_SUB(T, N, S)                 \
static inline Vector##N##S Vector##N##S##_Sub(        \
    Vector##N##S a,                                  \
    Vector##N##S b)                                  \
{                                                    \
    Vector##N##S result;                             \
                                                     \
    for (int i = 0; i < N; i++) {                    \
        result.data[i] = a.data[i] - b.data[i];        \
    }                                                \
                                                     \
    return result;                                   \
}

#define RM_DEFINE_VECTOR_NEGATE(T, N, S)             \
static inline Vector##N##S Vector##N##S##_Negate(    \
    Vector##N##S v)                                  \
{                                                    \
    Vector##N##S result;                             \
                                                     \
    for (int i = 0; i < N; i++) {                    \
        result.data[i] = -v.data[i];                  \
    }                                                \
                                                     \
    return result;                                   \
}

#define RM_DEFINE_VECTOR_SCALE(T, N, S)             \
static inline Vector##N##S Vector##N##S##_Scale(     \
    Vector##N##S v, T k)                             \
{                                                    \
    Vector##N##S result;                             \
                                                     \
    for (int i = 0; i < N; i++) {                    \
        result.data[i] = v.data[i] * k;               \
    }                                                \
                                                     \
    return result;                                   \
}

#define RM_DEFINE_VECTOR_DOT(T, N, S)               \
static inline T Vector##N##S##_Dot(                 \
    Vector##N##S a,                                 \
    Vector##N##S b)                                 \
{                                                   \
    T result = (T)0;                                \
                                                    \
    for (int i = 0; i < N; i++) {                   \
        result += a.data[i] * b.data[i];             \
    }                                               \
                                                    \
    return result;                                  \
}


#define RM_DEFINE_VECTOR_BASIC(T, N, S) \
    RM_DEFINE_VECTOR_ZERO(T, N, S)           \
    RM_DEFINE_VECTOR_ADD(T, N, S)            \
    RM_DEFINE_VECTOR_SUB(T, N, S)            \
    RM_DEFINE_VECTOR_NEGATE(T, N, S)         \
    RM_DEFINE_VECTOR_SCALE(T, N, S)          \
    RM_DEFINE_VECTOR_DOT(T, N, S)

#define RM_DEFINE_VECTOR_BASIC_TYPES(N) \
    RM_DEFINE_VECTOR_BASIC(float, N, F) \
    RM_DEFINE_VECTOR_BASIC(double, N, D)


RM_DEFINE_VECTOR_BASIC_TYPES(2)
RM_DEFINE_VECTOR_BASIC_TYPES(3)
RM_DEFINE_VECTOR_BASIC_TYPES(4)
RM_DEFINE_VECTOR_BASIC_TYPES(5)
RM_DEFINE_VECTOR_BASIC_TYPES(6)
RM_DEFINE_VECTOR_BASIC_TYPES(7)
RM_DEFINE_VECTOR_BASIC_TYPES(8)
RM_DEFINE_VECTOR_BASIC_TYPES(9)
RM_DEFINE_VECTOR_BASIC_TYPES(10)
RM_DEFINE_VECTOR_BASIC_TYPES(11)
RM_DEFINE_VECTOR_BASIC_TYPES(12)
RM_DEFINE_VECTOR_BASIC_TYPES(13)
RM_DEFINE_VECTOR_BASIC_TYPES(14)
RM_DEFINE_VECTOR_BASIC_TYPES(15)
RM_DEFINE_VECTOR_BASIC_TYPES(16)


#undef RM_DEFINE_VECTOR_ZERO
#undef RM_DEFINE_VECTOR_ADD
#undef RM_DEFINE_VECTOR_SUB
#undef RM_DEFINE_VECTOR_NEGATE
#undef RM_DEFINE_VECTOR_SCALE
#undef RM_DEFINE_VECTOR_DOT

#undef RM_DEFINE_VECTOR_BASIC
#undef RM_DEFINE_VECTOR_BASIC_TYPES

#endif // ROBOTMATH_VECTORBASIC_H
