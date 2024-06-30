#include "less.h"

#include "../Utility/macros.h"

namespace hotia
{

Trinary operator<(const Interval& a, double d)
{
    __m256d dPack = _mm256_set1_pd(d);
    __m256d infLess = _mm256_cmp_pd(a.infs, dPack, LESS);
    __m256d supLess = _mm256_cmp_pd(a.sups, dPack, LESS);

    Trinary isLess;
    if (SIZED_ALL(supLess, a.intNum))
        isLess = T;
    else if (SIZED_ANY(infLess, a.intNum))
        isLess = TF;
    else
        isLess = F;

    return isLess && a.Def();
}

Trinary operator<=(const Interval& a, double d)
{
    __m256d dPack = _mm256_set1_pd(d);
    __m256d infLess = _mm256_cmp_pd(a.infs, dPack, LESS_EQUAL);
    __m256d supLess = _mm256_cmp_pd(a.sups, dPack, LESS_EQUAL);

    Trinary isLess;
    if (SIZED_ALL(supLess, a.intNum))
        isLess = T;
    else if (SIZED_ANY(infLess, a.intNum))
        isLess = TF;
    else
        isLess = F;

    return isLess && a.Def();
}

} // End namespace hotia