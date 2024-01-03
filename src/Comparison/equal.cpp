#include "equal.h"

#include <bit>

#include "../Utility/macros.h"

namespace hotia
{

Trinary operator==(const Interval& a, double d)
{
	__m256d dPack = _mm256_set1_pd(d);
	__m256d aboveInf = _mm256_cmp_pd(dPack, a.infs, GREATER_EQUAL);
	__m256d belowSup = _mm256_cmp_pd(dPack, a.sups, LESS_EQUAL);

	uint32_t aboveInfMask = _mm256_movemask_pd(aboveInf);
	uint32_t belowSupMask = _mm256_movemask_pd(belowSup);

	uint32_t containerMask = (1 << a.intNum) - 1;

	uint32_t mask = aboveInfMask & belowSupMask & containerMask;

	return mask ? TF : F;
}

} // End namespace hotia