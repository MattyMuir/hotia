#include "horizontal.h"

#include <bit>

#include "../Utility/extract.h"

namespace hotia
{

double HMin(__m256d p)
{
	__m256d shuf = _mm256_permute4x64_pd(p, 0b00'00'11'10);
	__m256d mins = _mm256_min_pd(p, shuf);
	shuf = _mm256_permute_pd(mins, 1);
	mins = _mm256_min_pd(mins, shuf);
	return EXTRACT(mins, 0);
}

double HMax(__m256d p)
{
	__m256d shuf = _mm256_permute4x64_pd(p, 0b00'00'11'10);
	__m256d maxes = _mm256_max_pd(p, shuf);
	shuf = _mm256_permute_pd(maxes, 1);
	maxes = _mm256_max_pd(maxes, shuf);
	return EXTRACT(maxes, 0);
}

// Returns a mask with the first writeIdx bytes zeroed out
static inline uint32_t InsertByteMask(size_t writeIdx)
{
    return 0xff'ff'ff'ffULL << (writeIdx * 8);
}

static inline __m256d BytesToPack(uint32_t byteMask)
{
    __m128i bytes = _mm_cvtsi32_si128(byteMask);
    __m256i bytesExt = _mm256_cvtepi8_epi64(bytes);
    return _mm256_castsi256_pd(bytesExt);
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
    p = _mm256_blendv_pd(p, zero, BytesToPack(InsertByteMask(num)));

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

Trinary HAndOr(uint32_t p, uint32_t mask)
{
	static constexpr uint32_t invariant = 0x01'01'01'01;
	p &= mask;
	p |= invariant & ~mask;
	return HAndOr(p);
}

Trinary HAndOr(std::array<Trinary, 4> p, uint32_t mask)
{
	return HAndOr(std::bit_cast<uint32_t>(p), mask);
}

} // End namespace hotia