#include "recip.h"

#include <limits>

#include "../Utility/extract.h"
#include "../Reduction/reduction.h"
#include "../Utility/nudge.h"

static constexpr double Inf = std::numeric_limits<double>::infinity();

namespace hotia
{

static inline __m256d IsSplitting(__m256d infs, __m256d sups)
{
	__m256d signDif = _mm256_xor_pd(infs, sups);
	__m256d zero = _mm256_setzero_pd();
	__m256d infZero = _mm256_cmp_pd(infs, zero, EQUAL);
	__m256d supZero = _mm256_cmp_pd(sups, zero, EQUAL);
	__m256d zeroEndpoint = _mm256_or_pd(infZero, supZero);
	return _mm256_andnot_pd(zeroEndpoint, signDif);
}

Interval Reciprocal(const Interval& x, bool nudge)
{
	__m256d zero = _mm256_setzero_pd();
	__m256d recipInfs = _mm256_div_pd(_mm256_set1_pd(1.0), x.infs);
	recipInfs = _mm256_blendv_pd(recipInfs, _mm256_set1_pd(Inf), _mm256_cmp_pd(x.infs, zero, EQUAL));
	__m256d recipSups = _mm256_div_pd(_mm256_set1_pd(1.0), x.sups);
	recipSups = _mm256_blendv_pd(recipSups, _mm256_set1_pd(-Inf), _mm256_cmp_pd(x.sups, zero, EQUAL));

	// Insert -Inf into infs for splitting intervals
	__m256d newInfs[2], newSups[2];
	__m256d splitMask = IsSplitting(x.infs, x.sups);
	uint32_t splitBitMask = _mm256_movemask_pd(splitMask);

	newInfs[0] = _mm256_blendv_pd(recipSups, _mm256_set1_pd(-Inf), splitMask);
	newSups[0] = recipInfs;

	// Copy over properties
	Trinary def[8], cont[8];
	memcpy(def, x.def.data(), 4);
	memcpy(cont, x.cont.data(), 4);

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