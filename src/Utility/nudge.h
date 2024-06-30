#pragma once
#include <bit>
#include <limits>

#include <immintrin.h>

#include "macros.h"

namespace hotia
{

// Helpers
__m256d Abs(__m256d x);
__m256d IsFinite(__m256d x);
__m256d IsNotFinite(__m256d x);
__m256d IsInfinity(__m256d x);
__m256d IsNegInfinity(__m256d x);
__m256d IsNaN(__m256d x);

// Nudging
__m256d Next(__m256d x);
__m256d Prev(__m256d x);
__m256d BigNext(__m256d x);
__m256d BigPrev(__m256d x);

// Versions of next and prev which preserve zero
__m256d NextPZ(__m256d x);
__m256d PrevPZ(__m256d x);
__m256d MulNextPZ(double nudgeFactor, __m256d x);
__m256d MulPrevPZ(double nudgeFactor, __m256d x);
__m256d MulNextPZ(__m256d nudgeFactor, __m256d x);
__m256d MulPrevPZ(__m256d nudgeFactor, __m256d x);

template <uint64_t NudgeFactor>
__m256d MulNextPZ(__m256d x)
{
	constexpr double factor = std::bit_cast<double>(NudgeFactor);
	constexpr double posFac = 1.0 + factor;
	constexpr double negFac = 1.0 - factor;

	__m256d posPack = _mm256_set1_pd(posFac);
	__m256d negPack = _mm256_set1_pd(negFac);
	__m256d pos = _mm256_cmp_pd(x, _mm256_setzero_pd(), GREATER);
	__m256d scale = _mm256_blendv_pd(negPack, posPack, pos);
	__m256d nudged = _mm256_mul_pd(x, scale);

	// Deal with -Infinity
	static constexpr double Lowest = std::numeric_limits<double>::lowest();
	nudged = _mm256_blendv_pd(nudged, _mm256_set1_pd(Lowest), IsNegInfinity(x));

	return nudged;
}

template <uint64_t NudgeFactor>
__m256d MulPrevPZ(__m256d x)
{
	constexpr double factor = std::bit_cast<double>(NudgeFactor);
	constexpr double posFac = 1.0 - factor;
	constexpr double negFac = 1.0 + factor;

	__m256d posPack = _mm256_set1_pd(posFac);
	__m256d negPack = _mm256_set1_pd(negFac);
	__m256d pos = _mm256_cmp_pd(x, _mm256_setzero_pd(), GREATER);
	__m256d scale = _mm256_blendv_pd(negPack, posPack, pos);
	__m256d nudged = _mm256_mul_pd(x, scale);

	// Deal with Infinity
	static constexpr double Highest = std::numeric_limits<double>::max();
	nudged = _mm256_blendv_pd(nudged, _mm256_set1_pd(Highest), IsInfinity(x));

	return nudged;
}

} // End namespace hotia