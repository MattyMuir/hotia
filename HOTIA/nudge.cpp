#include "nudge.h"

#include <limits>

namespace hotia
{

__m256d IsFinite(__m256d x)
{
	static constexpr double Inf = std::numeric_limits<double>::infinity();
	__m256d infPack = _mm256_set1_pd(Inf);
	__m256d negInfPack = _mm256_set1_pd(-Inf);
	return _mm256_and_pd(_mm256_cmp_pd(x, negInfPack, 0x1e), _mm256_cmp_pd(x, infPack, 0x11));
}

__m256d Next(__m256d x)
{
	// This function is broken with input -0.0
	__m256i positive = _mm256_castpd_si256(_mm256_cmp_pd(x, _mm256_setzero_pd(), 0x1e));
	__m256i incr = _mm256_sub_epi64(_mm256_and_si256(positive, _mm256_set1_epi64x(2)), _mm256_set1_epi64x(1));
	__m256i isFinite = _mm256_castpd_si256(IsFinite(x));
	
	incr = _mm256_and_si256(incr, isFinite);

	return _mm256_castsi256_pd(_mm256_add_epi64(_mm256_castpd_si256(x), incr));
}

__m256d Prev(__m256d x)
{
	ValuePack<int64_t, 4> incr = ((pack <= 0).Cast<int64_t>() & 2) - 1;
	ValuePack<int64_t, 4> isFinite = isfinite(pack).Cast<int64_t>();
	incr &= isFinite;

	ValuePack<int64_t, 4> res = pack.Cast<int64_t>() + incr;
	ValuePack<int64_t, 4> signFlipMask = (pack == 0).Cast<int64_t>() & INT64_MIN;
	res ^= signFlipMask;

	return res.Cast<double>();
}

} // End namespace hotia