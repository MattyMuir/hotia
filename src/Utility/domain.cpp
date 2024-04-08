#include "domain.h"

namespace hotia
{

std::array<Trinary, 4> PackToTrinaries(__m256d infs, __m256d sups)
{
	uint32_t iMask = _mm256_movemask_pd(infs);
	uint32_t sMask = _mm256_movemask_pd(sups);

	uint32_t defInfs = iMask + (iMask << 7) + (iMask << 14) + (iMask << 21);
	uint32_t defSups = (sMask << 1) + (sMask << 8) + (sMask << 15) + (sMask << 22);

	uint32_t newDef = (defInfs & 0x01'01'01'01) | (defSups & 0x02'02'02'02);
	return std::bit_cast<std::array<Trinary, 4>>(newDef);
}

PackPair IntervalAbove(__m256d infs, __m256d sups, double x)
{
	__m256d xPack = _mm256_set1_pd(x);
	__m256d infGreater = _mm256_cmp_pd(infs, xPack, GREATER);
	__m256d supGreater = _mm256_cmp_pd(sups, xPack, GREATER);
	return { infGreater, supGreater };
}

__m256d IntervalContains(__m256d infs, __m256d sups, double x)
{
	__m256d xPack = _mm256_set1_pd(x);
	__m256d infBelow = _mm256_cmp_pd(infs, xPack, LESS_EQUAL);
	__m256d supAbove = _mm256_cmp_pd(sups, xPack, GREATER_EQUAL);
	return _mm256_and_pd(infBelow, supAbove);
}

__m256d IntervalEquals(__m256d infs, __m256d sups, double x)
{
	__m256d xPack = _mm256_set1_pd(x);
	__m256d infEqual = _mm256_cmp_pd(infs, xPack, EQUAL);
	__m256d supEqual = _mm256_cmp_pd(sups, xPack, EQUAL);
	return _mm256_and_pd(infEqual, supEqual);
}

} // End namespace hotia