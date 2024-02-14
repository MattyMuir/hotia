#include "trigutil.h"

#include "../Utility/macros.h"

namespace hotia
{

__m256i Quadrant(__m256d sin, __m256d cos)
{
	// Get sign of sin and cos
	__m256d zero = _mm256_setzero_pd();
	__m256i sinPos = DBL_TO_INT(_mm256_cmp_pd(sin, zero, GREATER));
	__m256i cosPos = DBL_TO_INT(_mm256_cmp_pd(cos, zero, GREATER));

	// Combine into quadrant
	sinPos = _mm256_and_si256(sinPos, _mm256_set1_epi64x(0b01));
	cosPos = _mm256_and_si256(cosPos, _mm256_set1_epi64x(0b10));
	return _mm256_or_si256(sinPos, cosPos);
}

__m256i IsQuad(__m256i quads, uint64_t desired)
{
	return _mm256_cmpeq_epi64(quads, _mm256_set1_epi64x(desired));
}

} // End namespace hotia