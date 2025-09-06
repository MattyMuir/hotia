#include "horizontal.h"

#include <bit>

#include "../Utility/extract.h"
#include "../Utility/macros.h"

namespace hotia
{

__m256d ContainerMask(size_t num)
{
	uint32_t bitMask = ~(0xff'ff'ff'ffULL << (num * 8));
	__m128i maskExt = _mm_cvtsi32_si128(bitMask);
	return INT_TO_DBL(_mm256_cvtepi8_epi64(maskExt));
}

double HMin(__m256d p)
{
	__m256d shuf = _mm256_permute4x64_pd(p, 0b00'00'11'10);
	__m256d mins = _mm256_min_pd(p, shuf);
	shuf = _mm256_permute_pd(mins, 1);
	mins = _mm256_min_pd(mins, shuf);
	return EXTRACT(mins, 0);
}

double HMin(__m256d p, size_t num)
{
	return HMin(_mm256_blendv_pd(_mm256_set1_pd(INFINITY), p, ContainerMask(num)));
}

double HMax(__m256d p)
{
	__m256d shuf = _mm256_permute4x64_pd(p, 0b00'00'11'10);
	__m256d maxes = _mm256_max_pd(p, shuf);
	shuf = _mm256_permute_pd(maxes, 1);
	maxes = _mm256_max_pd(maxes, shuf);
	return EXTRACT(maxes, 0);
}

double HMax(__m256d p, size_t num)
{
	return HMax(_mm256_blendv_pd(_mm256_set1_pd(-INFINITY), p, ContainerMask(num)));
}

double HSum(__m256d p)
{
    __m256d shuf, sum;
    shuf = _mm256_permute_pd(p, 0b0101);
    sum = _mm256_add_pd(p, shuf);
    shuf = _mm256_permute4x64_pd(sum, 0b00'00'00'10);
    sum = _mm256_add_pd(sum, shuf);
    return EXTRACT(sum, 0);
}

double HSum(__m256d p, size_t num)
{
    // Blend zero into inactive slots
    __m256d zero = _mm256_setzero_pd();
    p = _mm256_blendv_pd(zero, p, ContainerMask(num));

    // Horizontally sum
    return HSum(p);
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

static inline uint32_t ToByteMask(uint32_t mask)
{
	uint32_t maskExt = _pdep_u32(mask, 0x01'01'01'01);
	maskExt *= 0xff;
	return maskExt;
}

Trinary HAndOr(std::array<Trinary, 4> p, uint32_t mask)
{
	static constexpr uint32_t invariant = 0x01'01'01'01;
	uint32_t pInt = std::bit_cast<uint32_t>(p);
	uint32_t byteMask = ToByteMask(mask);
	pInt &= byteMask;
	pInt |= invariant & ~byteMask;
	return HAndOr(pInt);
}

Trinary HAndOr(std::array<Trinary, 4> p, __m256d mask)
{
	return HAndOr(p, _mm256_movemask_pd(mask));
}

} // End namespace hotia