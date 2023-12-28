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

} // End namespace hotia