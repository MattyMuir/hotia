#include "mul.h"

#include "../Utility/nudge.h"
#include "../Reduction/reduction.h"
#include "../Pairwise/pairwisemul.h"
#include "../PackArray/PackArray.h"

namespace hotia
{
Interval MulImpl(const Interval& a, const Interval& b, bool bigNudge)
{
	HANDLE_EMPTY(b);

	// Multiplication
	PackArray<4> infs, sups;
	PairwiseMultiply(infs.data(), sups.data(), a.infs, a.sups, b.infs, b.sups, a.intNum, b.intNum);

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
Interval operator*(const Interval& a, const Interval& b)
{
	HANDLE_EMPTY2(a, b);
	return MulImpl(a, b, false);
}

Interval operator*(const Interval& a, double d)
{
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

	return { newInfs, newSups, a.intNum, a.def, a.cont };
}

Interval operator*(double d, const Interval& a)
{
	return a * d;
}

} // End namespace hotia