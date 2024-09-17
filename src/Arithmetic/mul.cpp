#include "mul.h"

#include "../Utility/nudge.h"
#include "../Reduction/reduction.h"
#include "../Pairwise/pairwise4.h"
#include "../Utility/PackPair.h"

namespace hotia
{

__m256d Multiply(__m256d a, __m256d b)
{
	__m256d mul = _mm256_mul_pd(a, b);
	__m256d aIsZero = _mm256_cmp_pd(a, _mm256_setzero_pd(), EQUAL);
	__m256d bIsZero = _mm256_cmp_pd(b, _mm256_setzero_pd(), EQUAL);
	__m256d hasZero = _mm256_or_pd(aIsZero, bIsZero);
	mul = _mm256_andnot_pd(hasZero, mul);
	return mul;
}

struct MulSimd
{
	PackPair operator()(__m256d aInfs, __m256d aSups, __m256d bInfs, __m256d bSups) const
	{
		__m256d m1 = Multiply(aInfs, bInfs);
		__m256d m2 = Multiply(aInfs, bSups);
		__m256d m3 = Multiply(aSups, bInfs);
		__m256d m4 = Multiply(aSups, bSups);

		__m256d newInf = _mm256_min_pd(_mm256_min_pd(m1, m2), _mm256_min_pd(m3, m4));
		__m256d newSup = _mm256_max_pd(_mm256_max_pd(m1, m2), _mm256_max_pd(m3, m4));

		return { newInf, newSup };
	}
};

Interval MulImpl(const Interval& a, const Interval& b, bool bigNudge)
{
	HANDLE_EMPTY(b);

	// Multiplication
	__m256d infs[4], sups[4];
	Pairwise4<MulSimd>(infs, sups, a.infs, a.sups, b.infs, b.sups, a.intNum, b.intNum);

	// Nudging
	if (bigNudge)
	{
		for (size_t pi = 0; pi < (a.intNum * b.intNum + 3) / 4; pi++)
		{
			infs[pi] = BigPrev(infs[pi]);
			sups[pi] = BigNext(sups[pi]);
		}
	}
	else
	{
		for (size_t pi = 0; pi < (a.intNum * b.intNum + 3) / 4; pi++)
		{
			infs[pi] = Prev(infs[pi]);
			sups[pi] = Next(sups[pi]);
		}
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
	return Reduce(infs, sups, newDef, allDef, allCont, a.intNum * b.intNum);
}
Interval operator*(const Interval& a, const Interval& b)
{
	HANDLE_EMPTY2(a, b);
	return MulImpl(a, b, false);
}

Interval MulZero(const Interval& a)
{
	size_t intNum = (a.Num() > 0) ? 1 : 0;
	return Interval{ _mm256_setzero_pd(), _mm256_setzero_pd(), intNum, { a.Def(), F, F, F }, a.allDef, a.allCont };
}

Interval operator*(const Interval& a, double d)
{
	if (d == 0)
		return MulZero(a);

	HANDLE_EMPTY(a);

	__m256d dPack = _mm256_set1_pd(d);
	__m256d newInfs, newSups;
	if (d < 0)
	{
		newInfs = Prev(_mm256_mul_pd(a.sups, dPack));
		newSups = Next(_mm256_mul_pd(a.infs, dPack));
	}
	else
	{
		newInfs = Prev(_mm256_mul_pd(a.infs, dPack));
		newSups = Next(_mm256_mul_pd(a.sups, dPack));
	}

	return Interval{ newInfs, newSups, a.intNum, a.def, a.allDef, a.allCont };
}

Interval operator*(double d, const Interval& a)
{
	return a * d;
}

} // End namespace hotia