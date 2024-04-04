#include "horizontal.h"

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

} // End namespace hotia