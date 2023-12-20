#include "reduction.h"

#include "../Utility/extract.h"
#include "simdsort.h"

namespace hotia
{

Interval Reduce(const PackArray<4>& infs, const PackArray<4>& sups, const Trinary* def, const Trinary* cont, size_t num)
{
	// == Sorting ==
	alignas(32) auto sortedInfs = SimdSort(infs, num);
	alignas(32) auto sortedSups = SimdSort(sups, num);

	// == Reduction ==
	alignas(32) double newInfs[4];
	alignas(32) double newSups[4];

	double currentInf = ExtractFromArray(sortedInfs, 0);
	size_t currentIdx = 0, infIdx = 1, supIdx = 0;
	while (infIdx < num)
	{
		double infHead = ExtractFromArray(sortedInfs, infIdx);
		double supHead = ExtractFromArray(sortedSups, supIdx);

		if (infHead <= supHead) infIdx++;
		else
		{
			// Supremum encountered
			supIdx++;
			if (infIdx == supIdx) // End of interval reached
			{
				// Add interval
				newInfs[currentIdx] = currentInf;
				newSups[currentIdx] = supHead;
				currentIdx++;

				// Reset currentInterval
				currentInf = infHead;

				// Only space for one more interval, exit and complete
				if (currentIdx == 3) break;
			}
		}
	}

	// Add final interval
	newInfs[currentIdx] = currentInf;
	newSups[currentIdx] = ExtractFromArray(sortedSups, num - 1);
	size_t newNum = currentIdx + 1;

	// == Property Tracking ==
	Interval ret;
	auto& newDef = ret.def;
	auto& newCont = ret.cont;

	// Initialize all properties to T
	bool firstSource[4] = { true, true, true, true };

	for (size_t sourceIdx = 0; sourceIdx < num; sourceIdx++)
	{
		size_t destIdx;
		for (destIdx = 1; destIdx < newNum; destIdx++)
			if (newInfs[destIdx] > ExtractFromArray(infs, sourceIdx)) break;
		destIdx--;

		if (firstSource[destIdx])
		{
			newDef[destIdx] = def[sourceIdx];
			newCont[destIdx] = cont[sourceIdx];
			firstSource[destIdx] = false;
		}
		else
		{
			newDef[destIdx] = Trinary::AndOr(newDef[destIdx], def[sourceIdx]);
			newCont[destIdx] &= cont[sourceIdx];
		}
	}

	// Populate 'ret'
	ret.intNum = newNum;
	ret.infs = _mm256_load_pd(newInfs);
	ret.sups = _mm256_load_pd(newSups);

	return ret;
}

} // End namespace hotia