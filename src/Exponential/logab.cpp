#include "logab.h"

#include "../Utility/macros.h"
#include "../Utility/domain.h"

namespace hotia
{

Interval log(const Interval& b, const Interval& x)
{
	STOREN(b.infs, bInfs);
	STOREN(b.sups, bSups);
	STOREN(x.infs, xInfs);
	STOREN(x.sups, xSups);

	// Determine resulting domains of b and x
	__m256d zero = _mm256_setzero_pd();
	__m256d bDefInfs = _mm256_cmp_pd(b.infs, zero, GREATER);
	__m256d bDefSups = _mm256_cmp_pd(b.sups, zero, GREATER_EQUAL);
	__m256d xDefInfs = _mm256_cmp_pd(x.infs, zero, GREATER);
	__m256d xDefSups = _mm256_cmp_pd(x.sups, zero, GREATER_EQUAL);

	size_t writeIdx = 0;
	double newInfs[16], newSups[16];
	for (size_t bIdx = 0; bIdx < b.intNum; bIdx++)
	{
		for (size_t xIdx = 0; xIdx < x.intNum; xIdx++)
		{

		}
	}
}

} // End namespace hotia