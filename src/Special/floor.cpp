#include "floor.h"

#include "../Utility/macros.h"
#include "../Reduction/reduction.h"

namespace hotia
{

Interval floor(const Interval& x)
{
	HANDLE_EMPTY(x);

	STOREN(x.infs, infs);
	STOREN(x.sups, sups);

	bool allCont = x.allCont;
	__m256d iota = _mm256_setr_pd(0.0, 1.0, 2.0, 3.0);

	std::array<uint32_t, 4> newDef;

	__m256d newInfs[4], newSups[4];
	size_t splitNum;
	for (size_t i = 0; i < x.intNum; i++)
	{
		// Calculate infs
		double min = std::floor(infsMem[i]);
		__m256d range = _mm256_add_pd(iota, _mm256_set1_pd(min));
		newInfs[i] = range;

		// Calculate splitNum
		splitNum = std::floor(supsMem[i] - min + 1);
		if (splitNum > 1) allCont = false;

		// Calculate sups
		if (splitNum > 4)
			newSups[i] = _mm256_blend_pd(range, _mm256_set1_pd(std::floor(supsMem[i])), 0b1000);
		else
			newSups[i] = range;

		// Properties
		uint32_t defState = x.def[i].State();
		uint32_t defExt = defState + (defState << 8) + (defState << 16) + (defState << 24);
		defExt >>= (4 - splitNum) * 8;
		newDef[i] = defExt;
	}

	size_t finalNum = x.intNum * 4;

	Interval ret = Reduce(newInfs, newSups, (const Trinary*)newDef.data(), x.allDef, allCont, finalNum);
	ret.allDef = x.allDef;
	return ret;
}

} // End namespace hotia