#pragma once
#include <immintrin.h>

#include "../Utility/unreachable.h"

namespace hotia
{

template <typename Functor>
void UnaryInterleave(Functor functor, __m256d* infsOut, __m256d* supsOut, __m256d infs, __m256d sups, size_t intNum)
{
	if (intNum <= 2)
	{
		__m256d interleaved = _mm256_insertf128_pd(infs, _mm256_castpd256_pd128(sups), 1);
		__m256d res = functor(interleaved);
		*infsOut = res;
		*supsOut = _mm256_castpd128_pd256(_mm256_extractf128_pd(res, 1));
	}
	else
	{
		*infsOut = functor(infs);
		*supsOut = functor(sups);
	}
}

template <typename Functor>
void UnaryInterleave(__m256d* infsOut, __m256d* supsOut, __m256d infs, __m256d sups, size_t intNum)
{
	return UnaryInterleave(Functor{}, infsOut, supsOut, infs, sups, intNum);
}

template <typename Functor>
void UnaryInterleave2(__m256d* infsA, __m256d* infsB, __m256d* supsA, __m256d* supsB, __m256d infs, __m256d sups, size_t intNum)
{
	if (intNum <= 2)
	{
		__m256d interleaved = _mm256_insertf128_pd(infs, _mm256_castpd256_pd128(sups), 1);
		auto [a, b] = Functor{}(interleaved);
		*infsA = a;
		*infsB = b;
		*supsA = _mm256_castpd128_pd256(_mm256_extractf128_pd(a, 1));
		*supsB = _mm256_castpd128_pd256(_mm256_extractf128_pd(b, 1));
	}
	else
	{
		auto [ia, ib] = Functor{}(infs);
		auto [sa, sb] = Functor{}(sups);

		*infsA = ia;
		*infsB = ib;
		*supsA = sa;
		*supsB = sb;
	}
}

} // End namespace hotia