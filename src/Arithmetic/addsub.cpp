#include "addsub.h"

#include "../Utility/nudge.h"
#include "../Reduction/reduction.h"
#include "../Pairwise/pairwise.h"
#include "../PackArray/PackArray.h"

namespace hotia
{

struct SimdAdd
{
	inline __m256d operator()(__m256d a, __m256d b) const
	{
		return _mm256_add_pd(a, b);
	}
};

struct SimdSub
{
	inline __m256d operator()(__m256d a, __m256d b) const
	{
		return _mm256_sub_pd(a, b);
	}
};

Interval operator+(const Interval& a, const Interval& b)
{
	// Addition
	PackArray<4> infs, sups;
	PairwiseCombine<SimdAdd>(infs.data(), a.infs, b.infs, a.intNum, b.intNum);
	PairwiseCombine<SimdAdd>(sups.data(), a.sups, b.sups, a.intNum, b.intNum);

	// Nudging
	for (size_t pi = 0; pi < (a.intNum * b.intNum + 3) / 4; pi++)
	{
		infs[pi] = Prev(infs[pi]);
		sups[pi] = Next(sups[pi]);
	}

	std::array<Trinary, 16> def, cont;

	// Property tracking
	size_t idx = 0;
	for (size_t aIdx = 0; aIdx < a.intNum; aIdx++)
	{
		for (size_t bIdx = 0; bIdx < b.intNum; bIdx++)
		{
			def[idx] = a.def[aIdx] && b.def[bIdx];
			cont[idx] = Trinary{ a.cont[aIdx].Inf() && b.cont[bIdx].Inf(), true};
			idx++;
		}
	}

	// Reduction
	return Reduce(infs.data(), sups.data(), def.data(), cont.data(), a.intNum * b.intNum);
}

Interval operator-(const Interval& a, const Interval& b)
{
	// Subtraction
	PackArray<4> infs, sups;
	PairwiseCombine<SimdSub>(infs.data(), a.infs, b.sups, a.intNum, b.intNum);
	PairwiseCombine<SimdSub>(sups.data(), a.sups, b.infs, a.intNum, b.intNum);

	// Nudging
	for (size_t pi = 0; pi < (a.intNum * b.intNum + 3) / 4; pi++)
	{
		infs[pi] = Prev(infs[pi]);
		sups[pi] = Next(sups[pi]);
	}

	std::array<Trinary, 16> def, cont;

	// Property tracking
	size_t idx = 0;
	for (size_t aIdx = 0; aIdx < a.intNum; aIdx++)
	{
		for (size_t bIdx = 0; bIdx < b.intNum; bIdx++)
		{
			def[idx] = a.def[aIdx] && b.def[bIdx];
			cont[idx] = Trinary{ a.cont[aIdx].Inf() && b.cont[bIdx].Inf(), true };
			idx++;
		}
	}

	// Reduction
	return Reduce(infs.data(), sups.data(), def.data(), cont.data(), a.intNum * b.intNum);
}

} // End namespace hotia