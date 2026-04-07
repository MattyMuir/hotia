#include "horizontal.h"

#include <bit>

#include "../Utility/extract.h"
#include "../Utility/macros.h"

namespace hotia
{

__m256d ContainerMask(size_t num)
{
	uint64_t m = 0b0000111100000000'0001111000000000'0011110000000000'0111100000000000ULL << num;
	__m128i mp = _mm_cvtsi64_si128(m);
	mp = _mm_srai_epi16(mp, 15);
	return _mm256_castsi256_pd(_mm256_cvtepi16_epi64(mp));
}

uint32_t BitmaskToBytemask(uint32_t mask)
{
	uint32_t maskExt = _pdep_u32(mask, 0x01'01'01'01);
	maskExt *= 0xff;
	return maskExt;
}

double HMin(__m256d p)
{
	__m128d lo = _mm256_castpd256_pd128(p);
	__m128d hi = _mm256_extractf128_pd(p, 1);
	__m128d mins = _mm_min_pd(lo, hi);
	__m128d shuf = _mm_shuffle_pd(mins, mins, 0b01);
	mins = _mm_min_sd(mins, shuf);
	return _mm_cvtsd_f64(mins);
}

double HMin(__m256d p, size_t num)
{
	return HMin(_mm256_blendv_pd(_mm256_set1_pd(INFINITY), p, ContainerMask(num)));
}

double HMax(__m256d p)
{
	__m128d lo = _mm256_castpd256_pd128(p);
	__m128d hi = _mm256_extractf128_pd(p, 1);
	__m128d maxs = _mm_max_pd(lo, hi);
	__m128d shuf = _mm_shuffle_pd(maxs, maxs, 0b01);
	maxs = _mm_max_sd(maxs, shuf);
	return _mm_cvtsd_f64(maxs);
}

double HMax(__m256d p, size_t num)
{
	return HMax(_mm256_blendv_pd(_mm256_set1_pd(-INFINITY), p, ContainerMask(num)));
}

double HSum(__m256d p)
{
	__m128d lo = _mm256_castpd256_pd128(p);
	__m128d hi = _mm256_extractf128_pd(p, 1);
	__m128d sums = _mm_add_pd(lo, hi);
	__m128d shuf = _mm_shuffle_pd(sums, sums, 0b01);
	sums = _mm_add_sd(sums, shuf);
	return _mm_cvtsd_f64(sums);
}

double HSum(__m256d p, size_t num)
{
    return HSum(_mm256_and_pd(p, ContainerMask(num)));
}

uint8_t HAnd(uint32_t p)
{
	uint32_t shuf = p >> 16;
	uint32_t anded = p & shuf;
	shuf = anded >> 8;
	return (uint8_t)(shuf & anded);
}

uint8_t HOr(uint32_t p)
{
	uint32_t shuf = p >> 16;
	uint32_t ored = p | shuf;
	shuf = ored >> 8;
	return (uint8_t)(shuf | ored);
}

Trinary HAndOr(uint32_t p)
{
	uint8_t newInf = HAnd(p);
	uint8_t newSup = HOr(p);
	uint8_t newState = (newInf & INFMASK) | (newSup & SUPMASK);
	return (TrinaryImpl)newState;
}

Trinary HAndOr(std::array<Trinary, 4> p, uint32_t mask)
{
	static constexpr uint32_t invariant = 0x01'01'01'01;
	uint32_t pInt = std::bit_cast<uint32_t>(p);
	uint32_t byteMask = BitmaskToBytemask(mask);
	pInt &= byteMask;
	pInt |= invariant & ~byteMask;
	return HAndOr(pInt);
}

Trinary HAndOr(std::array<Trinary, 4> p, __m256d mask)
{
	return HAndOr(p, _mm256_movemask_pd(mask));
}

} // End namespace hotia