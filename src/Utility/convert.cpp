#include "convert.h"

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

} // End namespace hotia