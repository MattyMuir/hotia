#include "addsub.h"

#include <limits>

#include "../Utility/nudge.h"
#include "../Reduction/reduction.h"
#include "../Pairwise/pairwise.h"
#include "../PackArray/PackArray.h"

namespace hotia
{

struct SimdAddToNeg
{
	inline __m256d operator()(__m256d a, __m256d b) const
	{
		__m256d sum = _mm256_add_pd(a, b);
		__m256d notNan = _mm256_cmp_pd(sum, sum, EQUAL);
		__m256d infinityPack = _mm256_set1_pd(-std::numeric_limits<double>::infinity());
		sum = _mm256_blendv_pd(infinityPack, sum, notNan);
		return sum;
	}
};

struct SimdAddToPos
{
	inline __m256d operator()(__m256d a, __m256d b) const
	{
		__m256d sum = _mm256_add_pd(a, b);
		__m256d notNan = _mm256_cmp_pd(sum, sum, EQUAL);
		__m256d infinityPack = _mm256_set1_pd(std::numeric_limits<double>::infinity());
		sum = _mm256_blendv_pd(infinityPack, sum, notNan);
		return sum;
	}
};

struct SimdSubToNeg
{
	inline __m256d operator()(__m256d a, __m256d b) const
	{
		__m256d sub = _mm256_sub_pd(a, b);
		__m256d notNan = _mm256_cmp_pd(sub, sub, EQUAL);
		__m256d infinityPack = _mm256_set1_pd(-std::numeric_limits<double>::infinity());
		sub = _mm256_blendv_pd(infinityPack, sub, notNan);
		return sub;
	}
};

struct SimdSubToPos
{
	inline __m256d operator()(__m256d a, __m256d b) const
	{
		__m256d sub = _mm256_sub_pd(a, b);
		__m256d notNan = _mm256_cmp_pd(sub, sub, EQUAL);
		__m256d infinityPack = _mm256_set1_pd(std::numeric_limits<double>::infinity());
		sub = _mm256_blendv_pd(infinityPack, sub, notNan);
		return sub;
	}
};

Interval operator+(const Interval& a, const Interval& b)
{
	HANDLE_EMPTY2(a, b);

	// Addition
	PackArray<4> infs, sups;
	PairwiseCombine<SimdAddToNeg>(infs.data(), a.infs, b.infs, a.intNum, b.intNum);
	PairwiseCombine<SimdAddToPos>(sups.data(), a.sups, b.sups, a.intNum, b.intNum);

	// Nudging
	for (size_t pi = 0; pi < (a.intNum * b.intNum + 3) / 4; pi++)
	{
		infs[pi] = Prev(infs[pi]);
		sups[pi] = Next(sups[pi]);
	}

	// Property tracking
	std::array<Trinary, 16> newDef;
	bool allDef = a.allDef && b.allDef;
	bool allCont = a.allCont && b.allCont;

	size_t idx = 0;
	for (size_t aIdx = 0; aIdx < a.intNum; aIdx++)
	{
		for (size_t bIdx = 0; bIdx < b.intNum; bIdx++)
		{
			newDef[idx] = a.def[aIdx] && b.def[bIdx];
			idx++;
		}
	}

	// Reduction
	return Reduce(infs.data(), sups.data(), newDef.data(), allDef, allCont, a.intNum * b.intNum);
}

Interval operator-(const Interval& a, const Interval& b)
{
	HANDLE_EMPTY2(a, b);

	// Subtraction
	PackArray<4> infs, sups;
	PairwiseCombine<SimdSubToNeg>(infs.data(), a.infs, b.sups, a.intNum, b.intNum);
	PairwiseCombine<SimdSubToPos>(sups.data(), a.sups, b.infs, a.intNum, b.intNum);

	// Nudging
	for (size_t pi = 0; pi < (a.intNum * b.intNum + 3) / 4; pi++)
	{
		infs[pi] = Prev(infs[pi]);
		sups[pi] = Next(sups[pi]);
	}

	// Property tracking
	std::array<Trinary, 16> newDef;
	bool allDef = a.allDef && b.allDef;
	bool allCont = a.allCont && b.allCont;

	size_t idx = 0;
	for (size_t aIdx = 0; aIdx < a.intNum; aIdx++)
	{
		for (size_t bIdx = 0; bIdx < b.intNum; bIdx++)
		{
			newDef[idx] = a.def[aIdx] && b.def[bIdx];
			idx++;
		}
	}

	// Reduction
	return Reduce(infs.data(), sups.data(), newDef.data(), allDef, allCont, a.intNum * b.intNum);
}

Interval operator+(const Interval& a, double d)
{
	HANDLE_EMPTY(a);

	__m256d dPack = _mm256_set1_pd(d);
	__m256d newInfs = Prev(_mm256_add_pd(a.infs, dPack));
	__m256d newSups = Next(_mm256_add_pd(a.sups, dPack));

	return Interval{ newInfs, newSups, a.intNum, a.def, a.allDef, a.allCont };
}

Interval operator+(double d, const Interval& a)
{
	return a + d;
}

Interval operator-(const Interval& a, double d)
{
	HANDLE_EMPTY(a);

	__m256d dPack = _mm256_set1_pd(d);
	__m256d newInfs = Prev(_mm256_sub_pd(a.infs, dPack));
	__m256d newSups = Next(_mm256_sub_pd(a.sups, dPack));

	return Interval{ newInfs, newSups, a.intNum, a.def, a.allDef, a.allCont };
}

Interval operator-(double d, const Interval& a)
{
	__m256d dPack = _mm256_set1_pd(d);
	__m256d newInfs = Prev(_mm256_sub_pd(dPack, a.sups));
	__m256d newSups = Next(_mm256_sub_pd(dPack, a.infs));

	return Interval{ newInfs, newSups, a.intNum, a.def, a.allDef, a.allCont };
}

} // End namespace hotia