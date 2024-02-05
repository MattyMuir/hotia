#include "greater.h"

#include "../Utility/macros.h"

namespace hotia
{

Trinary operator>(const Interval& a, double d)
{
    __m256d dPack = _mm256_set1_pd(d);
    __m256d infGreater = _mm256_cmp_pd(a.infs, dPack, GREATER);
    __m256d supGreater = _mm256_cmp_pd(a.sups, dPack, GREATER);
    int32_t infGreaterMask = _mm256_movemask_pd(infGreater);
    int32_t supGreaterMask = _mm256_movemask_pd(supGreater);

    // Get container mask
    uint32_t containerMask = (1 << a.intNum) - 1;

    if ((infGreaterMask & containerMask) == containerMask) return T;
    if (supGreaterMask & containerMask) return TF;
    else return F;
}

} // End namespace hotia