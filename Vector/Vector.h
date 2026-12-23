#ifndef ROBOTMATH_VECTOR_H
#define ROBOTMATH_VECTOR_H

#include <math.h>

#define RM_DEFINE_VECTOR(T, N, S) \
typedef struct {                  \
    T data[N];                    \
} Vector##N##S;


#define RM_DEFINE_VECTOR_ZERO(T, N, S)                 \
static inline Vector##N##S Vector##N##S##_Zero(void)     \
{                                                    \
    Vector##N##S result;                             \
                                                     \
    for (int i = 0; i < N; i++) {                    \
        result.data[i] = 0;        \
    }                                                \
                                                     \
    return result;                                   \
}


#define RM_DEFINE_VECTOR_ADD(T, N, S)                 \
static inline Vector##N##S Vector##N##S##_Add(        \
    Vector##N##S a,                                  \
    Vector##N##S b)                                  \
{                                                    \
    Vector##N##S result;                             \
                                                     \
    for (int i = 0; i < N; i++) {                    \
        result.data[i] = a.data[i] + b.data[i];        \
    }                                                \
                                                     \
    return result;                                   \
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


#define RM_DEFINE_VECTOR_LENGTH_SQUARED(T, N, S) \
static inline T Vector##N##S##_LengthSquared(    \
    Vector##N##S v)                             \
{                                                \
    return Vector##N##S##_Dot(v, v);             \
}


#define RM_DEFINE_VECTOR_LENGTH(T, N, S, SQRT)   \
static inline T Vector##N##S##_Length(           \
    Vector##N##S v)                             \
{                                                \
    return SQRT(Vector##N##S##_LengthSquared(v));\
}


#define RM_DEFINE_VECTOR_NORMALIZE(T, N, S)          \
static inline Vector##N##S Vector##N##S##_Normalize(\
    Vector##N##S v)                                  \
{                                                    \
    T length = Vector##N##S##_Length(v);             \
                                                     \
    if (length == (T)0) {                           \
        return Vector##N##S##_Zero();                \
    }                                                \
                                                     \
    return Vector##N##S##_Scale(v, (T)1 / length);    \
}


#define RM_DEFINE_VECTOR_DISTANCE_SQUARED(T, N, S) \
static inline T Vector##N##S##_DistanceSquared(    \
    Vector##N##S a,                                \
    Vector##N##S b)                                \
{                                                  \
    return Vector##N##S##_LengthSquared(           \
        Vector##N##S##_Sub(a, b));                  \
}


#define RM_DEFINE_VECTOR_DISTANCE(T, N, S)         \
static inline T Vector##N##S##_Distance(           \
    Vector##N##S a,                                \
    Vector##N##S b)                                \
{                                                  \
    return Vector##N##S##_Length(                  \
        Vector##N##S##_Sub(a, b));                  \
}


#define RM_DEFINE_VECTOR_ANGLE(T, N, S, ACOS)       \
static inline T Vector##N##S##_Angle(               \
    Vector##N##S a,                                 \
    Vector##N##S b)                                 \
{                                                    \
    T lengthA = Vector##N##S##_Length(a);            \
    T lengthB = Vector##N##S##_Length(b);            \
                                                     \
    if (lengthA == (T)0 || lengthB == (T)0) {        \
        return (T)NAN;                               \
    }                                                \
                                                     \
    T cosine = Vector##N##S##_Dot(a, b)              \
             / (lengthA * lengthB);                  \
                                                     \
    if (cosine > (T)1) {                            \
        cosine = (T)1;                               \
    } else if (cosine < (T)-1) {                    \
        cosine = (T)-1;                              \
    }                                                \
                                                     \
    return ACOS(cosine);                             \
}

#define RM_DEFINE_VECTOR_PROJECT(T, N, S)          \
static inline Vector##N##S Vector##N##S##_Project( \
    Vector##N##S a,                                \
    Vector##N##S b)                                \
{                                                   \
    T lengthSquared =                              \
        Vector##N##S##_LengthSquared(b);            \
                                                    \
    if (lengthSquared == (T)0) {                   \
        return Vector##N##S##_Zero();               \
    }                                               \
                                                    \
    T k = Vector##N##S##_Dot(a, b) / lengthSquared; \
                                                    \
    return Vector##N##S##_Scale(b, k);              \
}


#define RM_DEFINE_VECTOR_CROSS(T, S)                 \
static inline Vector3##S Vector3##S##_Cross(         \
    Vector3##S a,                                    \
    Vector3##S b)                                    \
{                                                    \
    Vector3##S result;                              \
                                                     \
    result.data[0] = a.data[1] * b.data[2]           \
                   - a.data[2] * b.data[1];          \
                                                     \
    result.data[1] = a.data[2] * b.data[0]           \
                   - a.data[0] * b.data[2];          \
                                                     \
    result.data[2] = a.data[0] * b.data[1]           \
                   - a.data[1] * b.data[0];          \
                                                     \
    return result;                                   \
}


#define RM_DEFINE_VECTOR_OPERATIONS(T, N, S, SQRT, ACOS) \
    RM_DEFINE_VECTOR(T, N, S)                \
    RM_DEFINE_VECTOR_ZERO(T, N, S)           \
    RM_DEFINE_VECTOR_ADD(T, N, S)            \
    RM_DEFINE_VECTOR_SUB(T, N, S)            \
    RM_DEFINE_VECTOR_NEGATE(T, N, S)         \
    RM_DEFINE_VECTOR_SCALE(T, N, S)          \
    RM_DEFINE_VECTOR_DOT(T, N, S)            \
    RM_DEFINE_VECTOR_LENGTH_SQUARED(T, N, S) \
    RM_DEFINE_VECTOR_LENGTH(T, N, S, SQRT)   \
    RM_DEFINE_VECTOR_NORMALIZE(T, N, S)      \
    RM_DEFINE_VECTOR_DISTANCE_SQUARED(T, N, S)    \
    RM_DEFINE_VECTOR_DISTANCE(T, N, S)       \
    RM_DEFINE_VECTOR_ANGLE(T, N, S, ACOS)    \
    RM_DEFINE_VECTOR_PROJECT(T, N, S)

#define RM_DEFINE_VECTOR_OPERATIONS_TYPES(N) \
    RM_DEFINE_VECTOR_OPERATIONS(float, N, F, sqrtf, acosf) \
    RM_DEFINE_VECTOR_OPERATIONS(double, N, D, sqrt, acos)


RM_DEFINE_VECTOR_OPERATIONS_TYPES(2)
RM_DEFINE_VECTOR_OPERATIONS_TYPES(3)
RM_DEFINE_VECTOR_OPERATIONS_TYPES(4)
RM_DEFINE_VECTOR_OPERATIONS_TYPES(5)
RM_DEFINE_VECTOR_OPERATIONS_TYPES(6)
RM_DEFINE_VECTOR_OPERATIONS_TYPES(7)
RM_DEFINE_VECTOR_OPERATIONS_TYPES(8)
RM_DEFINE_VECTOR_OPERATIONS_TYPES(9)
RM_DEFINE_VECTOR_OPERATIONS_TYPES(10)
RM_DEFINE_VECTOR_OPERATIONS_TYPES(11)
RM_DEFINE_VECTOR_OPERATIONS_TYPES(12)
RM_DEFINE_VECTOR_OPERATIONS_TYPES(13)
RM_DEFINE_VECTOR_OPERATIONS_TYPES(14)
RM_DEFINE_VECTOR_OPERATIONS_TYPES(15)
RM_DEFINE_VECTOR_OPERATIONS_TYPES(16)

RM_DEFINE_VECTOR_CROSS(float, F)
RM_DEFINE_VECTOR_CROSS(double, D)

#undef RM_DEFINE_VECTOR
#undef RM_DEFINE_VECTOR_ZERO
#undef RM_DEFINE_VECTOR_ADD
#undef RM_DEFINE_VECTOR_SUB
#undef RM_DEFINE_VECTOR_NEGATE
#undef RM_DEFINE_VECTOR_SCALE
#undef RM_DEFINE_VECTOR_DOT
#undef RM_DEFINE_VECTOR_LENGTH_SQUARED
#undef RM_DEFINE_VECTOR_LENGTH
#undef RM_DEFINE_VECTOR_NORMALIZE
#undef RM_DEFINE_VECTOR_DISTANCE_SQUARED
#undef RM_DEFINE_VECTOR_DISTANCE
#undef RM_DEFINE_VECTOR_ANGLE
#undef RM_DEFINE_VECTOR_PROJECT

#undef RM_DEFINE_VECTOR_CROSS

#undef RM_DEFINE_VECTOR_OPERATIONS
#undef RM_DEFINE_VECTOR_OPERATIONS_TYPES

#endif // ROBOTMATH_VECTOR_H
