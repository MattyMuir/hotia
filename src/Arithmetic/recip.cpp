#include "recip.h"

#include <limits>

#include "../Utility/extract.h"
#include "../Reduction/reduction.h"
#include "../Utility/nudge.h"

static constexpr double Inf = std::numeric_limits<double>::infinity();

namespace hotia
{

static inline bool IsSplitting(double inf, double sup)
{
	return (inf > 0) != (sup > 0);
}

static inline __m256d IsSplitting(__m256d infs, __m256d sups)
{
	return _mm256_xor_pd(infs, sups);
}

Interval Reciprocal(const Interval& x, bool nudge)
{
	__m256d recipInfs = _mm256_div_pd(_mm256_set1_pd(1.0), x.infs);
	__m256d recipSups = _mm256_div_pd(_mm256_set1_pd(1.0), x.sups);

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

/*
Interval Reciprocal(const Interval& x, bool nudge)
{
	double infs[8], sups[8];
	Trinary def[8];
	Trinary cont[8];

	size_t writeIdx = 0;
	for (size_t i = 0; i < x.intNum; i++)
	{
		double inf = EXTRACT(x.infs, i);
		double sup = EXTRACT(x.sups, i);
		if (IsSplitting(inf, sup))
		{
			def[writeIdx] = x.def[i];
			cont[writeIdx] = x.cont[i];
			infs[writeIdx] = -Inf;
			sups[writeIdx++] = 1.0 / inf;

			def[writeIdx] = x.def[i];
			cont[writeIdx] = x.cont[i];
			infs[writeIdx] = 1.0 / sup;
			sups[writeIdx++] = Inf;
		}
		else
		{
			def[writeIdx] = x.def[i];
			cont[writeIdx] = x.cont[i];

			infs[writeIdx] = (sup == 0) ? -Inf : 1.0 / sup;
			sups[writeIdx++] = 1.0 / inf;
		}
	}

	// Loading and nudging
	alignas(32) __m256d infPacks[2];
	alignas(32) __m256d supPacks[2];
	for (size_t i = 0; i < 2; i++) infPacks[i] = _mm256_loadu_pd(infs + i * 4);
	for (size_t i = 0; i < 2; i++) supPacks[i] = _mm256_loadu_pd(sups + i * 4);

	if (nudge)
	{
		for (size_t i = 0; i < 2; i++) infPacks[i] = Prev(infPacks[i]);
		for (size_t i = 0; i < 2; i++) supPacks[i] = Next(supPacks[i]);
	}

	return Reduce(infPacks, supPacks, def, cont, writeIdx);
}
*/

} // End namespace hotia