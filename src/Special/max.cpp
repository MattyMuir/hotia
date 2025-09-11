#include "max.h"

#include "../Utility/macros.h"
#include "../Pairwise/pairwise21.h"
#include "../Reduction/reduction.h"
#include "../Reduction/reduce4.h"

namespace hotia
{

struct MaxSimd
{
	__m256d operator()(__m256d a, __m256d b) const
	{
		return _mm256_max_pd(a, b);
	}
};

Interval max(const Interval& a, const Interval& b)
{
	HANDLE_EMPTY2(a, b);
	DISPATCH_SCALAR2(max, a, b);

	// Mins
	__m256d newInfs[4], newSups[4];
	Pairwise21<MaxSimd>(newInfs, a.infs, b.infs, a.intNum, b.intNum);
	Pairwise21<MaxSimd>(newSups, a.sups, b.sups, a.intNum, b.intNum);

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

Interval max(const Interval& a, double d)
{
	HANDLE_EMPTY(a);

	__m256d dPack = _mm256_set1_pd(d);
	__m256d newInfs = _mm256_max_pd(a.infs, dPack);
	__m256d newSups = _mm256_max_pd(a.sups, dPack);

	return Reduce4(newInfs, newSups, a.def.data(), a.allDef, a.allCont, a.intNum);
}

Interval max(double d, const Interval& a)
{
	return max(a, d);
}

} // End namespace hotia