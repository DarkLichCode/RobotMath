#ifndef ROBOTMATH_VECTORGEOMETRY_H
#define ROBOTMATH_VECTORGEOMETRY_H

#include "VectorTypes.h"
#include "VectorBasic.h"
#include "VectorNorm.h"

#include <math.h>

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


#define RM_DEFINE_VECTOR_GEOMETRY(T, N, S, ACOS)    \
    RM_DEFINE_VECTOR_DISTANCE_SQUARED(T, N, S)      \
    RM_DEFINE_VECTOR_DISTANCE(T, N, S)              \
    RM_DEFINE_VECTOR_ANGLE(T, N, S, ACOS)           \
    RM_DEFINE_VECTOR_PROJECT(T, N, S)

#define RM_DEFINE_VECTOR_GEOMETRY_TYPES(N)          \
    RM_DEFINE_VECTOR_GEOMETRY(float, N, F, acosf)   \
    RM_DEFINE_VECTOR_GEOMETRY(double, N, D, acos)


RM_DEFINE_VECTOR_GEOMETRY_TYPES(2)
RM_DEFINE_VECTOR_GEOMETRY_TYPES(3)
RM_DEFINE_VECTOR_GEOMETRY_TYPES(4)
RM_DEFINE_VECTOR_GEOMETRY_TYPES(5)
RM_DEFINE_VECTOR_GEOMETRY_TYPES(6)
RM_DEFINE_VECTOR_GEOMETRY_TYPES(7)
RM_DEFINE_VECTOR_GEOMETRY_TYPES(8)
RM_DEFINE_VECTOR_GEOMETRY_TYPES(9)
RM_DEFINE_VECTOR_GEOMETRY_TYPES(10)
RM_DEFINE_VECTOR_GEOMETRY_TYPES(11)
RM_DEFINE_VECTOR_GEOMETRY_TYPES(12)
RM_DEFINE_VECTOR_GEOMETRY_TYPES(13)
RM_DEFINE_VECTOR_GEOMETRY_TYPES(14)
RM_DEFINE_VECTOR_GEOMETRY_TYPES(15)
RM_DEFINE_VECTOR_GEOMETRY_TYPES(16)


#undef RM_DEFINE_VECTOR_DISTANCE_SQUARED
#undef RM_DEFINE_VECTOR_DISTANCE
#undef RM_DEFINE_VECTOR_ANGLE
#undef RM_DEFINE_VECTOR_PROJECT

#undef RM_DEFINE_VECTOR_GEOMETRY
#undef RM_DEFINE_VECTOR_GEOMETRY_TYPES

#endif // ROBOTMATH_VECTORGEOMETRY_H
