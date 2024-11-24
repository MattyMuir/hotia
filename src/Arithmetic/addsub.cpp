#include "addsub.h"

#include <limits>

#include "../Utility/nudge.h"
#include "../Reduction/reduction.h"
#include "../Pairwise/pairwise.h"

namespace hotia
{

struct AddSimd
{
	__m256d operator()(__m256d a, __m256d b) const
	{
		return _mm256_add_pd(a, b);
	}
};

struct SubSimd
{
	__m256d operator()(__m256d a, __m256d b) const
	{
		return _mm256_sub_pd(a, b);
	}
};

Interval operator+(const Interval& a, const Interval& b)
{
	HANDLE_EMPTY2(a, b);

	// Addition
	__m256d infs[4], sups[4];
	PairwiseCombine<AddSimd>(infs, a.infs, b.infs, a.intNum, b.intNum);
	PairwiseCombine<AddSimd>(sups, a.sups, b.sups, a.intNum, b.intNum);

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
		for (size_t bIdx = 0; bIdx < b.intNum; bIdx++)
			newDef[idx++] = a.def[aIdx] && b.def[bIdx];

	// Reduction
	return Reduce(infs, sups, newDef, allDef, allCont, a.intNum * b.intNum);
}

Interval operator-(const Interval& a, const Interval& b)
{
	HANDLE_EMPTY2(a, b);

	// Subtraction
	__m256d infs[4], sups[4];
	PairwiseCombine<SubSimd>(infs, a.infs, b.sups, a.intNum, b.intNum);
	PairwiseCombine<SubSimd>(sups, a.sups, b.infs, a.intNum, b.intNum);

	// Nudging
	for (size_t pi = 0; pi < (a.intNum * b.intNum + 3) / 4; pi++)
	{
		infs[pi] = PrevPZ(infs[pi]);
		sups[pi] = NextPZ(sups[pi]);
	}

	// Property tracking
	std::array<Trinary, 16> newDef;
	bool allDef = a.allDef && b.allDef;
	bool allCont = a.allCont && b.allCont;

	size_t idx = 0;
	for (size_t aIdx = 0; aIdx < a.intNum; aIdx++)
		for (size_t bIdx = 0; bIdx < b.intNum; bIdx++)
			newDef[idx++] = a.def[aIdx] && b.def[bIdx];

	// Reduction
	return Reduce(infs, sups, newDef, allDef, allCont, a.intNum * b.intNum);
}

Interval add(const Interval& a, const Interval& b)
{
	return a + b;
}

Interval sub(const Interval& a, const Interval& b)
{
	return a - b;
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
	__m256d newInfs = PrevPZ(_mm256_sub_pd(a.infs, dPack));
	__m256d newSups = NextPZ(_mm256_sub_pd(a.sups, dPack));

	return Interval{ newInfs, newSups, a.intNum, a.def, a.allDef, a.allCont };
}

Interval operator-(double d, const Interval& a)
{
	__m256d dPack = _mm256_set1_pd(d);
	__m256d newInfs = PrevPZ(_mm256_sub_pd(dPack, a.sups));
	__m256d newSups = NextPZ(_mm256_sub_pd(dPack, a.infs));

	return Interval{ newInfs, newSups, a.intNum, a.def, a.allDef, a.allCont };
}

Interval add(const Interval& a, double d)
{
	return a + d;
}

Interval add(double d, const Interval& a)
{
	return d + a;
}

Interval sub(const Interval& a, double d)
{
	return a - d;
}

Interval sub(double d, const Interval& a)
{
	return d - a;
}

} // End namespace hotia