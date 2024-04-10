#pragma once
#include <immintrin.h>

#include "../Utility/unreachable.h"

namespace hotia
{

template <typename Functor, size_t Num>
void UnaryInterleaveFixed(Functor functor, __m256d* infsOut, __m256d* supsOut, __m256d infs, __m256d sups)
{
	if constexpr (Num == 1)
	{
		__m256d supsShuf = _mm256_broadcastsd_pd(_mm256_castpd256_pd128(sups));
		__m256d interleaved = _mm256_blend_pd(infs, supsShuf, 0b0010);
		__m256d res = functor(interleaved);
		*infsOut = res;
		*supsOut = _mm256_permute4x64_pd(res, 0b11'10'00'01);
	}
	if constexpr (Num == 2)
	{
		__m256d supsShuf = _mm256_permute4x64_pd(sups, 0b01'00'00'00);
		__m256d interleaved = _mm256_blend_pd(infs, supsShuf, 0b1100);
		__m256d res = functor(interleaved);
		*infsOut = res;
		*supsOut = _mm256_permute4x64_pd(res, 0b00'00'11'10);
	}
	if constexpr (Num > 2)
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
void UnaryInterleave(Functor functor, __m256d* infsOut, __m256d* supsOut, __m256d infs, __m256d sups, size_t intNum)
{
	switch (intNum)
	{
	case 1:
		UnaryInterleaveFixed<Functor, 1>(functor, infsOut, supsOut, infs, sups);
		return;
	case 2:
		UnaryInterleaveFixed<Functor, 2>(functor, infsOut, supsOut, infs, sups);
		return;
	case 3:
		UnaryInterleaveFixed<Functor, 3>(functor, infsOut, supsOut, infs, sups);
		return;
	case 4:
		UnaryInterleaveFixed<Functor, 4>(functor, infsOut, supsOut, infs, sups);
		return;
	default: unreachable;
	}
}

template <typename Functor, size_t Num>
void UnaryInterleave2Fixed(__m256d* infsA, __m256d* infsB, __m256d* supsA, __m256d* supsB, __m256d infs, __m256d sups)
{
	if constexpr (Num == 1)
	{
		__m256d supsShuf = _mm256_broadcastsd_pd(_mm256_castpd256_pd128(sups));
		__m256d interleaved = _mm256_blend_pd(infs, supsShuf, 0b0010);
		auto [a, b] = Functor{}(interleaved);
		*infsA = a;
		*infsB = b;
		*supsA = _mm256_permute4x64_pd(a, 0b11'10'00'01);
		*supsB = _mm256_permute4x64_pd(b, 0b11'10'00'01);
	}
	if constexpr (Num == 2)
	{
		__m256d supsShuf = _mm256_permute4x64_pd(sups, 0b01'00'00'00);
		__m256d interleaved = _mm256_blend_pd(infs, supsShuf, 0b1100);
		auto [a, b] = Functor{}(interleaved);
		*infsA = a;
		*infsB = b;
		*supsA = _mm256_permute4x64_pd(a, 0b00'00'11'10);
		*supsB = _mm256_permute4x64_pd(b, 0b00'00'11'10);
	}
	if constexpr (Num > 2)
	{
		auto [ia, ib] = Functor{}(infs);
		auto [sa, sb] = Functor{}(infs);

		*infsA = ia;
		*infsB = ib;
		*supsA = sa;
		*supsB = sb;
	}
}

template <typename Functor>
void UnaryInterleave2(__m256d* infsA, __m256d* infsB, __m256d* supsA, __m256d* supsB, __m256d infs, __m256d sups, size_t intNum)
{
	switch (intNum)
	{
	case 1:
		UnaryInterleave2Fixed<Functor, 1>(infsA, infsB, supsA, supsB, infs, sups);
		return;
	case 2:
		UnaryInterleave2Fixed<Functor, 2>(infsA, infsB, supsA, supsB, infs, sups);
		return;
	case 3:
		UnaryInterleave2Fixed<Functor, 3>(infsA, infsB, supsA, supsB, infs, sups);
		return;
	case 4:
		UnaryInterleave2Fixed<Functor, 4>(infsA, infsB, supsA, supsB, infs, sups);
		return;
	default: unreachable;
	}
}

} // End namespace hotia