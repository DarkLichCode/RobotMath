#ifndef ROBOTMATH_VECTOR3_H
#define ROBOTMATH_VECTOR3_H

#include "VectorTypes.h"

#define RM_DEFINE_VECTOR_CROSS(S)                 \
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

RM_DEFINE_VECTOR_CROSS(D)
RM_DEFINE_VECTOR_CROSS(F)

#undef RM_DEFINE_VECTOR_CROSS

#endif // ROBOTMATH_VECTOR3_H
