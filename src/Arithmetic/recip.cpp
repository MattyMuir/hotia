#include "recip.h"

#include <limits>

#include "../Utility/extract.h"
#include "../Reduction/reduction.h"
#include "../Utility/nudge.h"

static constexpr double Inf = std::numeric_limits<double>::infinity();

namespace hotia
{

static inline __m256d IsSplitting(__m256d infs, __m256d sups, __m256d infNonzero, __m256d supNonzero)
{
	__m256d signDif = _mm256_xor_pd(infs, sups);
	__m256d nonzeroEndpoints = _mm256_and_pd(infNonzero, supNonzero);
	return _mm256_and_pd(nonzeroEndpoints, signDif);
}

Interval Reciprocal(const Interval& x, bool nudge)
{
	HANDLE_EMPTY(x);

	// Pre-compute reciprocals of infs and sups
	__m256d recipInfs = _mm256_div_pd(_mm256_set1_pd(1.0), x.infs);
	__m256d recipSups = _mm256_div_pd(_mm256_set1_pd(1.0), x.sups);

	// Find which endpoints are zero (or very small)
	__m256d infNonzero = IsFinite(recipInfs);
	__m256d supNonzero = IsFinite(recipSups);

	// Update signs of reciprocals
	recipInfs = _mm256_blendv_pd(_mm256_set1_pd(Inf), recipInfs, infNonzero);
	recipSups = _mm256_blendv_pd(_mm256_set1_pd(-Inf), recipSups, supNonzero);

	// Calculate splitting mask
	__m256d splitMask = IsSplitting(x.infs, x.sups, infNonzero, supNonzero);
	uint32_t splitBitMask = _mm256_movemask_pd(splitMask);
	uint32_t discontMask = splitBitMask & ((1 << x.intNum) - 1);
	bool allCont = x.allCont && (discontMask == 0);

	// Insert -Inf into infs for splitting intervals
	__m256d newInfs[2], newSups[2];
	newInfs[0] = _mm256_blendv_pd(recipSups, _mm256_set1_pd(-Inf), splitMask);
	newSups[0] = recipInfs;

	// Copy over first four properties
	Trinary def[16];
	memcpy(def, x.def.data(), 4);

	// Finish second-half of splitting intervals
	size_t writeIdx = x.intNum;
	for (size_t i = 0; i < x.intNum; i++)
	{
		if (splitBitMask & 1)
		{
			EXTRACT(newInfs[writeIdx / 4], writeIdx % 4) = EXTRACT(recipSups, i);
			EXTRACT(newSups[writeIdx / 4], writeIdx % 4) = Inf;
			def[writeIdx] = x.def[i];
			writeIdx++;
		}
		splitBitMask >>= 1;
	}

	// Nudging
	if (nudge)
	{
		for (size_t packIdx = 0; packIdx < 2; packIdx++)
		{
			newInfs[packIdx] = Prev(newInfs[packIdx]);
			newSups[packIdx] = Next(newSups[packIdx]);
		}
	}

	return Reduce(newInfs, newSups, def, x.allDef, allCont, writeIdx);
}

} // End namespace hotia