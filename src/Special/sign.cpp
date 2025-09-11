#include "sign.h"

#include <limits>

#include "../Utility/macros.h"
#include "../Utility/extract.h"
#include "../Utility/horizontal.h"
#include "../Utility/domain.h"

namespace hotia
{

Interval sign(const Interval& x)
{
	HANDLE_EMPTY(x);
	DISPATCH_SCALAR(sign, x);

	// Identify which intervals have pos, neg, and zero
	__m256d zero = _mm256_setzero_pd();
	__m256d hasNeg = _mm256_cmp_pd(x.infs, zero, LESS);
	__m256d hasPos = _mm256_cmp_pd(x.sups, zero, GREATER);
	__m256d hasZero = IntervalContains(x.infs, x.sups, 0);

	// Trim to container size
	uint32_t hasNegMask = _mm256_movemask_pd(hasNeg) & ((1 << x.intNum) - 1);
	uint32_t hasPosMask = _mm256_movemask_pd(hasPos) & ((1 << x.intNum) - 1);
	uint32_t hasZeroMask = _mm256_movemask_pd(hasZero) & ((1 << x.intNum) - 1);

	// Merge def properties
	Trinary negDef = HAndOr(x.def, hasNegMask);
	Trinary posDef = HAndOr(x.def, hasPosMask);
	Trinary zeroDef = HAndOr(x.def, hasZeroMask);

	// Combine into final result
	std::array<double, 4> newInfs;
	std::array<Trinary, 4> newDef;
	size_t writeIdx = 0;
	if (hasNegMask)
	{
		newInfs[writeIdx] = -1.0;
		newDef[writeIdx] = negDef;
		writeIdx++;
	}
	if (hasZeroMask)
	{
		newInfs[writeIdx] = 0.0;
		newDef[writeIdx] = zeroDef;
		writeIdx++;
	}
	if (hasPosMask)
	{
		newInfs[writeIdx] = 1.0;
		newDef[writeIdx] = posDef;
		writeIdx++;
	}

	bool allCont = x.allCont && (writeIdx <= 1);
	return Interval{ _mm256_loadu_pd(newInfs.data()), _mm256_loadu_pd(newInfs.data()), writeIdx, newDef, x.allDef, allCont };
}

} // End namespace hotia