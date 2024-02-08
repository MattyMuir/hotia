#include "sin.h"

#include "../Utility/macros.h"
#include "../Utility/constants.h"
#include "../Reduction/reduce4.h"

#define QUADRANT_0 3
#define QUADRANT_1 1
#define QUADRANT_2 0
#define QUADRANT_3 2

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

Interval sin(const Interval& x)
{
	// Compute sincos of infs
	__m256d infCos;
	__m256d infSin = _mm256_sincos_pd(&infCos, x.infs);

	// Compute sincos of sups
	__m256d supCos;
	__m256d supSin = _mm256_sincos_pd(&supCos, x.sups);

	// Compute quadrant
	__m256i infQuad = Quadrant(infSin, infCos);
	__m256i supQuad = Quadrant(supSin, supCos);

	// Find spanning intervals
	__m256d del = _mm256_sub_pd(x.sups, x.infs);
	__m256i spanning = DBL_TO_INT(_mm256_cmp_pd(del, _mm256_set1_pd(PI2_DOWN), GREATER_EQUAL));

	// Find intervals with bottom inf
	__m256i quad3Pack = _mm256_set1_epi64x(QUADRANT_3);
	__m256i infQuad3 = _mm256_cmpeq_epi64(infQuad, quad3Pack);
	__m256i supQuad3 = _mm256_cmpeq_epi64(supQuad, quad3Pack);
	__m256i bottomInf = _mm256_xor_si256(infQuad3, supQuad3); // One is quad3, but not both
	bottomInf = _mm256_or_si256(bottomInf, spanning); // Spanning intervals also have bottom inf

	// Find intervals with top sup
	__m256i quad0Pack = _mm256_set1_epi64x(QUADRANT_0);
	__m256i infQuad0 = _mm256_cmpeq_epi64(infQuad, quad0Pack);
	__m256i supQuad0 = _mm256_cmpeq_epi64(supQuad, quad0Pack);
	__m256i topSup = _mm256_xor_si256(infQuad0, supQuad0); // One is quad0, but not both
	topSup = _mm256_or_si256(topSup, spanning); // Spanning intervals also have top sup

	// Blend bottoms into infs and sups
	__m256d newInfs = _mm256_min_pd(infSin, supSin);
	newInfs = _mm256_blendv_pd(newInfs, _mm256_set1_pd(-1.0), INT_TO_DBL(bottomInf));

	__m256d newSups = _mm256_max_pd(infSin, supSin);
	newSups = _mm256_blendv_pd(newSups, _mm256_set1_pd(1.0), INT_TO_DBL(topSup));

	return Reduce4(newInfs, newSups, x.def.data(), x.cont.data(), x.intNum);
}

} // End namespace hotia