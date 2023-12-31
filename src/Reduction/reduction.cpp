#include "reduction.h"

#include <bit>

#include "../Utility/extract.h"
#include "../Utility/macros.h"
#include "simdsort.h"

namespace hotia
{

static inline std::array<double, 16> StorePackArray(__m256d* arr)
{
	std::array<double, 16> ret;
	for (size_t i = 0; i < 4; i++)
		_mm256_storeu_pd(ret.data() + i * 4, arr[i]);
	return ret;
}

static inline size_t FindContainer(double sup, __m256d sups)
{
	__m256d supPack = _mm256_set1_pd(sup);
	__m256d supBelow = _mm256_cmp_pd(supPack, sups, LESS_EQUAL);
	uint32_t bitMask = _mm256_movemask_pd(supBelow);
	size_t idx = std::countr_zero(bitMask);
	return idx;
}

static inline std::pair<size_t, bool> ReduceValues(double* newInfs, double* newSups, double* sortedInfs, double* sortedSups, size_t num)
{
	bool lossyReduction = false;
	newInfs[0] = sortedInfs[0];
	size_t currentIdx = 0, infIdx = 1, supIdx = 0;
	while (infIdx < num)
	{
		double infHead = sortedInfs[infIdx];
		double supHead = sortedSups[supIdx];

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
				newInfs[currentIdx] = infHead;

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

	// Add last sup
	newSups[currentIdx] = sortedSups[num - 1];

	return { currentIdx + 1, lossyReduction };
}

static inline std::pair<std::array<Trinary, 4>, std::array<Trinary, 4>> CalculateProperties(const __m256d* sups, double* newSups, Trinary* def, Trinary* cont, size_t num)
{
	std::array<Trinary, 4> newDef, newCont;

	// Initialize all properties to T
	bool firstSource[4] = { true, true, true, true };

	for (size_t sourceIdx = 0; sourceIdx < num; sourceIdx++)
	{
		// Find containing interval
		double sup = ExtractFromArray(sups, sourceIdx);
		size_t destIdx = FindContainer(sup, _mm256_loadu_pd(newSups));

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

	return { newDef, newCont };
}

Interval Reduce(const __m256d* infs, const __m256d* sups, const Trinary* def, const Trinary* cont, size_t num)
{
	// Prepare return value
	Interval ret;

	// == Sorting ==
	__m256d sortedInfsPacks[4];
	__m256d sortedSupsPacks[4];
	SimdSort(sortedInfsPacks, infs, num);
	SimdSort(sortedSupsPacks, sups, num);

	// Store to memory
	auto sortedInfs = StorePackArray(sortedInfsPacks);
	auto sortedSups = StorePackArray(sortedSupsPacks);

	// == Reduction ==
	double newInfs[4];
	double newSups[4];
	auto [newNum, lossyReduction] = ReduceValues(newInfs, newSups, sortedInfs.data(), sortedSups.data(), num);

	// == Property Tracking ==
	auto& newDef = ret.def;
	auto& newCont = ret.cont;

	// Initialize all properties to T
	bool firstSource[4] = { true, true, true, true };

	for (size_t sourceIdx = 0; sourceIdx < num; sourceIdx++)
	{
		// Find containing interval
		double sup = ExtractFromArray(sups, sourceIdx);
		size_t destIdx = FindContainer(sup, _mm256_loadu_pd(newSups));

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
	ret.infs = _mm256_loadu_pd(newInfs);
	ret.sups = _mm256_loadu_pd(newSups);

	return ret;
}

} // End namespace hotia