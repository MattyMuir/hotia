#include "reduction.h"

#include "../Utility/extract.h"
#include "simdsort.h"

namespace hotia
{

Interval Reduce(const __m256d* infs, const __m256d* sups, const Trinary* def, const Trinary* cont, size_t num)
{
	// Prepare return value
	Interval ret;

	// == Sorting ==
	alignas(32) __m256d sortedInfs[4];
	alignas(32) __m256d sortedSups[4];
	SimdSort(sortedInfs, infs, num);
	SimdSort(sortedSups, sups, num);

	// == Reduction ==
	alignas(32) double newInfs[4];
	alignas(32) double newSups[4];

	bool lossyReduction = false;
	double currentInf = ExtractFromArray(sortedInfs, 0);
	newInfs[0] = currentInf;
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
				newSups[currentIdx] = supHead;
				currentIdx++;

				// Reset currentInterval
				currentInf = infHead;
				newInfs[currentIdx] = currentInf;

				// Final slot has been filled, yet more infimums remain => lossy reduction
				if (currentIdx == 4)
				{
					currentIdx--;
					lossyReduction = true;
					break;
				}
			}
		}
	}

	// Add final interval
	newSups[currentIdx] = ExtractFromArray(sortedSups, num - 1);
	size_t newNum = currentIdx + 1;

	// == Property Tracking ==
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

	if (lossyReduction) ret.cont[3] = F;

	// Populate 'ret'
	ret.intNum = newNum;
	ret.infs = _mm256_load_pd(newInfs);
	ret.sups = _mm256_load_pd(newSups);

	return ret;
}

} // End namespace hotia