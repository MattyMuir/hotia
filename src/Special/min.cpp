#include "min.h"

#include "../Utility/macros.h"
#include "../Pairwise/pairwise21.h"
#include "../Reduction/reduction.h"
#include "../Reduction/reduce4.h"

namespace hotia
{

struct MinSimd
{
	__m256d operator()(__m256d a, __m256d b) const
	{
		return _mm256_min_pd(a, b);
	}
};

Interval min(const Interval& a, const Interval& b)
{
	HANDLE_EMPTY2(a, b);
	DISPATCH_SCALAR2(min, a, b);

	// Mins
	__m256d newInfs[4], newSups[4];
	Pairwise21<MinSimd>(newInfs, a.infs, b.infs, a.intNum, b.intNum);
	Pairwise21<MinSimd>(newSups, a.sups, b.sups, a.intNum, b.intNum);

	// Property tracking
	std::array<Trinary, 16> newDef;
	bool newAllDef = a.allDef && b.allDef;
	bool newAllCont = a.allCont && b.allCont;

	size_t idx = 0;
	for (size_t aIdx = 0; aIdx < a.intNum; aIdx++)
		for (size_t bIdx = 0; bIdx < b.intNum; bIdx++)
			newDef[idx++] = a.def[aIdx] && b.def[bIdx];

	return Reduce(newInfs, newSups, newDef, newAllDef, newAllCont, a.intNum * b.intNum);
}

Interval min(const Interval& a, double d)
{
	HANDLE_EMPTY(a);

	__m256d dPack = _mm256_set1_pd(d);
	__m256d newInfs = _mm256_min_pd(a.infs, dPack);
	__m256d newSups = _mm256_min_pd(a.sups, dPack);

	return Reduce4(newInfs, newSups, a.def.data(), a.allDef, a.allCont, a.intNum);
}

Interval min(double d, const Interval& a)
{
	return min(a, d);
}

} // End namespace hotia