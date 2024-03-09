#include "abs.h"

#include "../Utility/nudge.h"
#include "../Reduction/reduce4.h"

namespace hotia
{

__m256d GetTwoSidedMask(__m256d infs, __m256d sups)
{
	return _mm256_xor_pd(infs, sups);
}

Interval abs(const Interval& x)
{
	HANDLE_EMPTY(x);

	__m256d twoSided = GetTwoSidedMask(x.infs, x.sups);

	__m256d absInfs = Abs(x.infs);
	__m256d absSups = Abs(x.sups);

	__m256d newInfs = _mm256_min_pd(absInfs, absSups);
	__m256d newSups = _mm256_max_pd(absInfs, absSups);

	// Blend 0 into infs for two-sided intervals
	__m256d zero = _mm256_setzero_pd();
	newInfs = _mm256_blendv_pd(newInfs, zero, twoSided);

	// Reduce and return
	return Reduce4(newInfs, newSups, x.def.data(), x.allDef, x.allCont, x.intNum);
}

} // End namespace hotia