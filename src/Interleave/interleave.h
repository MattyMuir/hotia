#pragma once
#include <immintrin.h>

#include "../Utility/unreachable.h"

namespace hotia
{

template <typename Functor>
void UnaryInterleave(Functor functor, __m256d* infsOut, __m256d* supsOut, __m256d infs, __m256d sups, size_t intNum)
{
	switch (intNum)
	{
	case 1:
	{
		__m256d interleaved = _mm256_broadcastsd_pd(_mm256_castpd256_pd128(sups));
		interleaved = _mm256_blend_pd(interleaved, infs, 0b0001);
		__m256d res = functor(interleaved);
		*infsOut = res;
		*supsOut = _mm256_castpd128_pd256(_mm256_extractf128_pd(res, 1));
	} break;
	case 2:
	{
		__m256d interleaved = _mm256_insertf128_pd(infs, _mm256_castpd256_pd128(sups), 1);
		__m256d res = functor(interleaved);
		*infsOut = res;
		*supsOut = _mm256_castpd128_pd256(_mm256_extractf128_pd(res, 1));
	} break;
	case 3:
	{
		__m256d infsShuf = _mm256_shuffle_pd(infs, infs, 0b0010);
		__m256d supsShuf = _mm256_shuffle_pd(sups, sups, 0b0010);

		// Force the compiler to treat these as opaque
		asm volatile("" : "+x"(infsShuf), "+x"(supsShuf));

		*infsOut = functor(infsShuf);
		*supsOut = functor(supsShuf);
	} break;
	case 4:
	{
		*infsOut = functor(infs);
		*supsOut = functor(sups);
	} break;
	default: unreachable;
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
	switch (intNum)
	{
	case 1:
	{
		__m256d interleaved = _mm256_broadcastsd_pd(_mm256_castpd256_pd128(sups));
		interleaved = _mm256_blend_pd(interleaved, infs, 0b0001);
		auto [a, b] = Functor{}(interleaved);
		*infsA = a;
		*supsA = _mm256_castpd128_pd256(_mm256_extractf128_pd(a, 1));
		*infsB = b;
		*supsB = _mm256_castpd128_pd256(_mm256_extractf128_pd(b, 1));
	} break;
	case 2:
	{
		__m256d interleaved = _mm256_insertf128_pd(infs, _mm256_castpd256_pd128(sups), 1);
		auto [a, b] = Functor{}(interleaved);
		*infsA = a;
		*supsA = _mm256_castpd128_pd256(_mm256_extractf128_pd(a, 1));
		*infsB = b;
		*supsB = _mm256_castpd128_pd256(_mm256_extractf128_pd(b, 1));
	} break;
	case 3:
	{
		auto [ia, ib] = Functor{}(_mm256_shuffle_pd(infs, infs, 0b0010));
		auto [sa, sb] = Functor{}(_mm256_shuffle_pd(sups, sups, 0b0010));
		*infsA = ia;
		*supsA = sa;
		*infsB = ib;
		*supsB = sb;
	} break;
	case 4:
	{
		auto [ia, ib] = Functor{}(infs);
		auto [sa, sb] = Functor{}(sups);
		*infsA = ia;
		*supsA = sa;
		*infsB = ib;
		*supsB = sb;
	} break;
	default: unreachable;
	}
}

} // End namespace hotia