#include "greater.h"

#include "../Utility/macros.h"

namespace hotia
{

Trinary operator>(const Interval& a, double d)
{
    __m256d dPack = _mm256_set1_pd(d);
    __m256d infGreater = _mm256_cmp_pd(a.infs, dPack, GREATER);
    __m256d supGreater = _mm256_cmp_pd(a.sups, dPack, GREATER);

    Trinary isGreater;
    if (SIZED_ALL(infGreater, a.intNum))
        isGreater = T;
    else if (SIZED_ANY(supGreater, a.intNum))
        isGreater = TF;
    else
        isGreater = F;

    return isGreater && a.Def();
}

Trinary operator>=(const Interval& a, double d)
{
    __m256d dPack = _mm256_set1_pd(d);
    __m256d infGreater = _mm256_cmp_pd(a.infs, dPack, GREATER_EQUAL);
    __m256d supGreater = _mm256_cmp_pd(a.sups, dPack, GREATER_EQUAL);

    Trinary isGreater;
    if (SIZED_ALL(infGreater, a.intNum))
        isGreater = T;
    else if (SIZED_ANY(supGreater, a.intNum))
        isGreater = TF;
    else
        isGreater = F;

    return isGreater && a.Def();
}

} // End namespace hotia