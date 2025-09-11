#include "addsub.h"

#include <limits>

#include "../Utility/nudge.h"
#include "../Utility/PackPair.h"
#include "../Reduction/reduction.h"
#include "../Pairwise/pairwise22.h"

namespace hotia
{

struct AddSimd
{
	PackPair operator()(__m256d a, __m256d b) const
	{
		__m256d s = _mm256_add_pd(a, b);
		__m256d ap = _mm256_sub_pd(s, b);
		__m256d bp = _mm256_sub_pd(s, ap);
		__m256d da = _mm256_sub_pd(a, ap);
		__m256d db = _mm256_sub_pd(b, bp);
		__m256d t = _mm256_add_pd(da, db);
		return { s, t };
	}
};

struct SubSimd
{
	PackPair operator()(__m256d a, __m256d b) const
	{
		__m256d s = _mm256_sub_pd(a, b);
		__m256d ap = _mm256_add_pd(s, b);
		__m256d bp = _mm256_sub_pd(s, ap);
		__m256d da = _mm256_sub_pd(a, ap);
		__m256d db = _mm256_add_pd(b, bp);
		__m256d t = _mm256_sub_pd(da, db);
		return { s, t };
	}
};

Interval operator+(const Interval& a, const Interval& b)
{
	return add(a, b);
}

Interval operator-(const Interval& a, const Interval& b)
{
	return sub(a, b);
}

Interval add(const Interval& a, const Interval& b)
{
	HANDLE_EMPTY2(a, b);
	DISPATCH_SCALAR2(add, a, b);

	// Addition
	__m256d infs[4], infsErr[4];
	__m256d sups[4], supsErr[4];
	Pairwise22<AddSimd>(infs, infsErr, a.infs, b.infs, a.intNum, b.intNum);
	Pairwise22<AddSimd>(sups, supsErr, a.sups, b.sups, a.intNum, b.intNum);

	// Nudging
	for (size_t pi = 0; pi < (a.intNum * b.intNum + 3) / 4; pi++)
	{
		infs[pi] = _mm256_blendv_pd(infs[pi], Prev(infs[pi]), _mm256_cmp_pd(infsErr[pi], _mm256_setzero_pd(), LESS));
		sups[pi] = _mm256_blendv_pd(sups[pi], Next(sups[pi]), _mm256_cmp_pd(supsErr[pi], _mm256_setzero_pd(), GREATER));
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

Interval sub(const Interval& a, const Interval& b)
{
	HANDLE_EMPTY2(a, b);
	DISPATCH_SCALAR2(sub, a, b);

	// Subtraction
	__m256d infs[4], infsErr[4];
	__m256d sups[4], supsErr[4];
	Pairwise22<SubSimd>(infs, infsErr, a.infs, b.sups, a.intNum, b.intNum);
	Pairwise22<SubSimd>(sups, supsErr, a.sups, b.infs, a.intNum, b.intNum);

	// Nudging
	for (size_t pi = 0; pi < (a.intNum * b.intNum + 3) / 4; pi++)
	{
		infs[pi] = _mm256_blendv_pd(infs[pi], Prev(infs[pi]), _mm256_cmp_pd(infsErr[pi], _mm256_setzero_pd(), LESS));
		sups[pi] = _mm256_blendv_pd(sups[pi], Next(sups[pi]), _mm256_cmp_pd(supsErr[pi], _mm256_setzero_pd(), GREATER));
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

Interval operator+(const Interval& a, double d)
{
	return add(a, d);
}

Interval operator+(double d, const Interval& a)
{
	return add(a, d);
}

Interval operator-(const Interval& a, double d)
{
	return sub(a, d);
}

Interval operator-(double d, const Interval& a)
{
	return sub(d, a);
}

Interval add(const Interval& a, double d)
{
	HANDLE_EMPTY(a);

	__m256d dPack = _mm256_set1_pd(d);
	auto [infs, infsErr] = AddSimd{}(a.infs, dPack);
	auto [sups, supsErr] = AddSimd{}(a.sups, dPack);

	infs = _mm256_blendv_pd(infs, Prev(infs), _mm256_cmp_pd(infsErr, _mm256_setzero_pd(), LESS));
	sups = _mm256_blendv_pd(sups, Next(sups), _mm256_cmp_pd(supsErr, _mm256_setzero_pd(), GREATER));

	return Interval{ infs, sups, a.intNum, a.def, a.allDef, a.allCont };
}

Interval add(double d, const Interval& a)
{
	return add(a, d);
}

Interval sub(const Interval& a, double d)
{
	HANDLE_EMPTY(a);

	__m256d dPack = _mm256_set1_pd(d);
	auto [infs, infsErr] = SubSimd{}(a.infs, dPack);
	auto [sups, supsErr] = SubSimd{}(a.sups, dPack);

	infs = _mm256_blendv_pd(infs, Prev(infs), _mm256_cmp_pd(infsErr, _mm256_setzero_pd(), LESS));
	sups = _mm256_blendv_pd(sups, Next(sups), _mm256_cmp_pd(supsErr, _mm256_setzero_pd(), GREATER));

	return Interval{ infs, sups, a.intNum, a.def, a.allDef, a.allCont };
}

Interval sub(double d, const Interval& a)
{
	HANDLE_EMPTY(a);

	__m256d dPack = _mm256_set1_pd(d);
	auto [infs, infsErr] = SubSimd{}(dPack, a.sups);
	auto [sups, supsErr] = SubSimd{}(dPack, a.infs);

	infs = _mm256_blendv_pd(infs, Prev(infs), _mm256_cmp_pd(infsErr, _mm256_setzero_pd(), LESS));
	sups = _mm256_blendv_pd(sups, Next(sups), _mm256_cmp_pd(supsErr, _mm256_setzero_pd(), GREATER));

	return Interval{ infs, sups, a.intNum, a.def, a.allDef, a.allCont };
}

} // End namespace hotia