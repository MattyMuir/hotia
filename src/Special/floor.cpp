#include "floor.h"

#include "../Utility/macros.h"
#include "../Reduction/reduce4.h"

namespace hotia
{

Interval floor(const Interval& x)
{
	HANDLE_EMPTY(x);

	Interval reduced = Reduce4(x.infs, x.sups, x.def.data(), x.allDef, x.allCont, x.intNum);
	STOREN(reduced.infs, infs);
	STOREN(reduced.sups, sups);

	std::array<Trinary, 4> newDef;
	bool allCont = reduced.allCont;
	double newInfs[4], newSups[4];
	size_t writeIdx = 0;
	for (size_t i = 0; i < reduced.intNum; i++)
	{
		double lower = std::floor(infsMem[i]);
		double del = std::floor(supsMem[i] - lower + 1);
		if (!std::isfinite(del))
		{
			newInfs[writeIdx] = lower;
			newSups[writeIdx] = std::floor(supsMem[i]);
			newDef[writeIdx] = reduced.def[i];
			writeIdx++;
			allCont = false;
			continue;
		}
		int64_t splitNum = (int64_t)del;
		if (splitNum > 1) allCont = false;

		while (writeIdx < 4 && splitNum > 0)
		{
			newInfs[writeIdx] = lower;
			newSups[writeIdx] = lower;
			newDef[writeIdx] = reduced.def[i];
			writeIdx++;
			splitNum--;
			lower += 1.0;
		}

		if (writeIdx == 4)
		{
			newSups[3] = std::floor(supsMem[reduced.intNum - 1]);
			break;
		}
	}

	return Interval{ _mm256_loadu_pd(newInfs), _mm256_loadu_pd(newSups), writeIdx, newDef, reduced.allDef, allCont };
}

} // End namespace hotia