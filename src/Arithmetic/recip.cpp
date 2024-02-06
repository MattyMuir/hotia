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
	__m256d zero = _mm256_setzero_pd();
	__m256d nonzeroEndpoints = _mm256_and_pd(infNonzero, supNonzero);
	return _mm256_and_pd(nonzeroEndpoints, signDif);
}

Interval Reciprocal(const Interval& x, bool nudge)
{
	__m256d zero = _mm256_setzero_pd();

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

	// Insert -Inf into infs for splitting intervals
	__m256d newInfs[2], newSups[2];
	newInfs[0] = _mm256_blendv_pd(recipSups, _mm256_set1_pd(-Inf), splitMask);
	newSups[0] = recipInfs;

	// Copy over properties
	Trinary def[8], cont[8];
	memcpy(def, x.def.data(), 4);
	memcpy(cont, x.cont.data(), 4);

	// Finish second-half of splitting intervals
	size_t writeIdx = x.intNum;
	for (size_t i = 0; i < x.intNum; i++)
	{
		if (splitBitMask & 1)
		{
			newInfs[writeIdx / 4][writeIdx % 4] = recipSups[i];
			newSups[writeIdx / 4][writeIdx % 4] = Inf;
			def[writeIdx] = x.def[i];
			cont[writeIdx] = x.cont[i];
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

	return Reduce(newInfs, newSups, def, cont, writeIdx);
}

} // End namespace hotia