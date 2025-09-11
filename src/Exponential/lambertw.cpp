#include "lambertw.h"

#include <MuirLambertW.h>

#include "../Utility/macros.h"
#include "../Utility/domain.h"
#include "../Utility/constants.h"
#include "../Utility/nudge.h"
#include "../Interleave/interleave.h"
#include "../Reduction/reduce4.h"

#include "../Double/dbl.h"

namespace hotia
{

struct LambertW0Simd
{
    __m256d operator()(__m256d x)
    {
        return MuirW0(x);
    }
};

Interval LambertW0(const Interval& x)
{
    HANDLE_EMPTY(x);

    // Determine properties
    auto [defInfs, defSups] = IntervalAbove(x.infs, x.sups, EM_DOWN);
    auto newDef = PackToTrinaries(defInfs, defSups);
    newDef = Trinary::AndArray(newDef, x.def);

    bool newAllDef = x.allDef && SIZED_ALL(defInfs, x.intNum);

    // Compute lambert w values
    __m256d newInfs, newSups;
    UnaryInterleave<LambertW0Simd>(&newInfs, &newSups, x.infs, x.sups, x.intNum);

    // Nudging
    newInfs = PrevN<4>(newInfs);
    newSups = NextN<4>(newSups);

    // Blend in minus one
    __m256d mOne = _mm256_set1_pd(-1);
    newInfs = _mm256_blendv_pd(mOne, newInfs, defInfs);

    return Reduce4(newInfs, newSups, newDef.data(), newAllDef, x.allCont, x.intNum);
}

struct LambertWM1Simd
{
    __m256d operator()(__m256d x)
    {
        return MuirWm1(x);
    }
};

Interval LambertWM1(const Interval& x)
{
    HANDLE_EMPTY(x);

    // Determine properties
    auto [defInfs, defSups] = IntervalOverlaps(x.infs, x.sups, EM_DOWN, 0);
    auto newDef = PackToTrinaries(defInfs, defSups);
    newDef = Trinary::AndArray(newDef, x.def);

    bool newAllDef = x.allDef && SIZED_ALL(defInfs, x.intNum);

    // Compute lambert w values
    __m256d infVals, supVals;
    UnaryInterleave<LambertWM1Simd>(&infVals, &supVals, x.infs, x.sups, x.intNum);

    // Nudging
    __m256d newInfs = PrevN<4>(supVals);
    __m256d newSups = NextN<4>(infVals);

    // Blend in -inf and -1
    __m256d negInf = _mm256_set1_pd(-std::numeric_limits<double>::infinity());
    __m256d negOne = _mm256_set1_pd(-1);
    __m256d infOverBranch = _mm256_cmp_pd(x.infs, _mm256_set1_pd(EM_DOWN), GREATER);
    __m256d supSubZero = _mm256_cmp_pd(x.sups, _mm256_setzero_pd(), LESS);
    newInfs = _mm256_blendv_pd(negInf, newInfs, supSubZero);
    newSups = _mm256_blendv_pd(negOne, newSups, infOverBranch);

    return Reduce4(newInfs, newSups, newDef.data(), newAllDef, x.allCont, x.intNum);
}

Interval lambertw(const Interval& branch, const Interval& x)
{
    HANDLE_EMPTY2(branch, x);
    DISPATCH_SCALAR2(lambertw, branch, x);
    auto branchPoint = branch.GetPoint();
    if (!branchPoint.has_value())
        return Interval::Empty();
}

Interval lambertw(double branch, const Interval& x)
{
    if (round(branch) != branch)
        return Interval::Empty();

    if (branch == 0.0) return LambertW0(x);
    if (branch == -1.0) return LambertWM1(x);

    return Interval::Empty();
}

Interval lambertw(const Interval& branch, double x)
{
    auto branchPoint = branch.GetPoint();
    if (!branchPoint.has_value())
        return Interval::Empty();

    return dbldbl::lambertw(branchPoint.value(), x);
}

} // End namespace hotia