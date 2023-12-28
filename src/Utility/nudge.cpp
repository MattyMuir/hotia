#include "nudge.h"

#include <limits>
#include <cstdint>

#include "../Utility/macros.h"

namespace hotia
{

__m256d IsFinite(__m256d x)
{
	static constexpr double Inf = std::numeric_limits<double>::infinity();
	return _mm256_and_pd(CMP(x, PACK1(-Inf), GREATER), CMP(x, PACK1(Inf), LESS));
}

__m256d Next(__m256d x)
{
	__m256i one = _mm256_set1_epi64x(1);
	__m256i two = _mm256_set1_epi64x(2);

	// This function is broken with input -0.0
	__m256i positive = TO_INT(CMP(x, ZERO, GREATER_EQUAL));
	__m256i incr = _mm256_sub_epi64(_mm256_and_si256(positive, two), one);
	__m256i isFinite = TO_INT(IsFinite(x));
	incr = _mm256_and_si256(incr, isFinite);

	return TO_DOUBLE(_mm256_add_epi64(TO_INT(x), incr));
}

__m256d Prev(__m256d x)
{
	__m256i one = _mm256_set1_epi64x(1);
	__m256i two = _mm256_set1_epi64x(2);

	__m256i nonPos = TO_INT(CMP(x, ZERO, LESS_EQUAL));
	__m256i incr = _mm256_sub_epi64(_mm256_and_si256(nonPos, two), one);
	__m256i isFinite = TO_INT(IsFinite(x));
	incr = _mm256_and_si256(incr, isFinite);

	// Deal with 0
	__m256i res = _mm256_add_epi64(TO_INT(x), incr);
	__m256i isZero = TO_INT(CMP(x, ZERO, EQUAL));
	__m256i signFlipMask = _mm256_and_si256(isZero, _mm256_set1_epi64x(0x8000000000000000));
	res = _mm256_xor_si256(res, signFlipMask);

	return TO_DOUBLE(res);
}

__m256d Next4(__m256d x)
{
	for (size_t i = 0; i < 4; i++)
		x = Next(x);
	return x;
}

__m256d Prev4(__m256d x)
{
	for (size_t i = 0; i < 4; i++)
		x = Prev(x);
	return x;
}

} // End namespace hotia