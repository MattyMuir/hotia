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
__m128d IsInfinity(__m128d x);
__m256d IsNegInfinity(__m256d x);
__m256d IsNaN(__m256d x);
__m256d IsDenorm(__m256d x);

// Nudging
double Next(double x);
double Prev(double x);
__m256d Next(__m256d x);
__m256d Prev(__m256d x);
__m256d BigNext(__m256d x);
__m256d BigPrev(__m256d x);
__m256d CNudge(__m256d x, __m256d dir);
__m128d PrevNext(__m128d x);

// Versions of next and prev which preserve zero
double NextPZ(double x);
double PrevPZ(double x);
__m256d NextPZ(__m256d x);
__m256d PrevPZ(__m256d x);
__m256d MulNextPZ(double NudgeFactor, __m256d x);
__m256d MulPrevPZ(double NudgeFactor, __m256d x);
__m256d MulNextPZ(__m256d NudgeFactor, __m256d x);
__m256d MulPrevPZ(__m256d NudgeFactor, __m256d x);

// Templates
template <int64_t Num>
double NextN(double x)
{
	// Constants
	static constexpr int64_t SignMask = (1LL << 63);

	if (x == std::numeric_limits<double>::infinity())
		return x;

	// Cast x to integers
	int64_t punn = std::bit_cast<int64_t>(x);

	// Determine increment based on sign of x
	int64_t incr = (std::bit_cast<int64_t>(x) & (1LL << 63)) ? -Num : Num;

	// Add incr to punn
	int64_t incremented = punn + incr;

	// If sign bit changed, flip bits (except sign bit)
	if ((punn ^ incremented) & (1LL << 63))
		incremented = (-incremented) & ~SignMask;

	return std::bit_cast<double>(incremented);
}

template <int64_t Num>
double PrevN(double x)
{
	// Constants
	static constexpr int64_t SignMask = (1LL << 63);

	if (x == std::numeric_limits<double>::infinity())
		return x;

	// Cast x to integers
	int64_t punn = std::bit_cast<int64_t>(x);

	// Determine increment based on sign of x
	int64_t incr = (std::bit_cast<int64_t>(x) & (1LL << 63)) ? Num : -Num;

	// Add incr to punn
	int64_t incremented = punn + incr;

	// If sign bit changed, flip bits (except sign bit)
	if ((punn ^ incremented) & (1LL << 63))
		incremented = (-incremented) | SignMask;

	return std::bit_cast<double>(incremented);
}

template <int64_t Num>
__m256d NextN(__m256d x)
{
	// Constants
	static constexpr int64_t SignMask = (1LL << 63);

	// Cast x to integers
	__m256i punn = DBL_TO_INT(x);

	// Determine increment based on sign of x
	__m256d negNum = _mm256_set1_pd(std::bit_cast<double>(-Num));
	__m256d posNum = _mm256_set1_pd(std::bit_cast<double>(Num));
	__m256i incr = DBL_TO_INT(_mm256_blendv_pd(posNum, negNum, x));

	// Add incr to punn
	__m256i incremented = _mm256_add_epi64(punn, incr);

	// If sign bit changed, flip bits (except sign bit)
	__m256i zero = _mm256_setzero_si256();
	__m256i flipped = _mm256_sub_epi64(zero, incremented);
	flipped = _mm256_and_si256(flipped, _mm256_set1_epi64x(~SignMask));
	__m256d signChanged = INT_TO_DBL(_mm256_xor_si256(punn, incremented));
	__m256d nudged = _mm256_blendv_pd(INT_TO_DBL(incremented), INT_TO_DBL(flipped), signChanged);

	// +Infinity remains unchanged
	__m256d infinity = _mm256_set1_pd(std::numeric_limits<double>::infinity());
	__m256d isFinite = _mm256_cmp_pd(nudged, infinity, LESS);
	__m256d clearMask = _mm256_or_pd(isFinite, infinity);
	nudged = _mm256_and_pd(nudged, clearMask);

	return nudged;
}

template <int64_t Num>
__m256d PrevN(__m256d x)
{
	// Constants
	static constexpr int64_t SignMask = (1LL << 63);

	// Cast x to integers
	__m256i punn = DBL_TO_INT(x);

	// Determine increment based on sign of x
	__m256d negNum = _mm256_set1_pd(std::bit_cast<double>(-Num));
	__m256d posNum = _mm256_set1_pd(std::bit_cast<double>(Num));
	__m256i incr = DBL_TO_INT(_mm256_blendv_pd(negNum, posNum, x));

	// Add incr to punn
	__m256i incremented = _mm256_add_epi64(punn, incr);

	// If sign bit changed, flip bits (except sign bit) and add 1 
	__m256i zero = _mm256_setzero_si256();
	__m256i flipped = _mm256_sub_epi64(zero, incremented);
	flipped = _mm256_or_si256(flipped, _mm256_set1_epi64x(SignMask));
	__m256d signChanged = INT_TO_DBL(_mm256_xor_si256(punn, incremented));
	__m256d nudged = _mm256_blendv_pd(INT_TO_DBL(incremented), INT_TO_DBL(flipped), signChanged);

	// -Infinity remains unchanged
	__m256d negInfinity = _mm256_set1_pd(-std::numeric_limits<double>::infinity());
	__m256d isFinite = _mm256_cmp_pd(nudged, negInfinity, GREATER);
	__m256d clearMask = _mm256_or_pd(isFinite, negInfinity);
	nudged = _mm256_and_pd(nudged, clearMask);

	return nudged;
}

} // End namespace hotia