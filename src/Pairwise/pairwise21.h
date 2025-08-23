#pragma once
#include <array>
#include <immintrin.h>

#include "permcontrols.h"
#include "../Utility/unreachable.h"

namespace hotia
{

template <typename Functor, size_t aNum, size_t bNum>
inline void DoPairwise21(__m256d* out, __m256d a, __m256d b)
{
	constexpr size_t numPacks = (aNum * bNum + 3) / 4;
	constexpr auto controls = PairwisePermControls<aNum, bNum>();

	if constexpr (numPacks >= 1)
	{
		__m256d aShuf = _mm256_permute4x64_pd(a, controls[0].first);
		__m256d bShuf = _mm256_permute4x64_pd(b, controls[0].second);
		out[0] = Functor{}(aShuf, bShuf);
	}
	if constexpr (numPacks >= 2)
	{
		__m256d aShuf = _mm256_permute4x64_pd(a, controls[1].first);
		__m256d bShuf = _mm256_permute4x64_pd(b, controls[1].second);
		out[1] = Functor{}(aShuf, bShuf);
	}
	if constexpr (numPacks >= 3)
	{
		__m256d aShuf = _mm256_permute4x64_pd(a, controls[2].first);
		__m256d bShuf = _mm256_permute4x64_pd(b, controls[2].second);
		out[2] = Functor{}(aShuf, bShuf);
	}
	if constexpr (numPacks >= 4)
	{
		__m256d aShuf = _mm256_permute4x64_pd(a, controls[3].first);
		__m256d bShuf = _mm256_permute4x64_pd(b, controls[3].second);
		out[3] = Functor{}(aShuf, bShuf);
	}
}

template <typename Functor>
void Pairwise21(__m256d* out, __m256d a, __m256d b, size_t aNum, size_t bNum)
{
	size_t nums = (bNum - 1) + (aNum - 1) * 4;

	switch (nums)
	{
	break; case 0b00'00: DoPairwise21<Functor, 1, 1>(out, a, b);
	break; case 0b00'01: DoPairwise21<Functor, 1, 2>(out, a, b);
	break; case 0b00'10: DoPairwise21<Functor, 1, 3>(out, a, b);
	break; case 0b00'11: DoPairwise21<Functor, 1, 4>(out, a, b);

	break; case 0b01'00: DoPairwise21<Functor, 2, 1>(out, a, b);
	break; case 0b01'01: DoPairwise21<Functor, 2, 2>(out, a, b);
	break; case 0b01'10: DoPairwise21<Functor, 2, 3>(out, a, b);
	break; case 0b01'11: DoPairwise21<Functor, 2, 4>(out, a, b);

	break; case 0b10'00: DoPairwise21<Functor, 3, 1>(out, a, b);
	break; case 0b10'01: DoPairwise21<Functor, 3, 2>(out, a, b);
	break; case 0b10'10: DoPairwise21<Functor, 3, 3>(out, a, b);
	break; case 0b10'11: DoPairwise21<Functor, 3, 4>(out, a, b);

	break; case 0b11'00: DoPairwise21<Functor, 4, 1>(out, a, b);
	break; case 0b11'01: DoPairwise21<Functor, 4, 2>(out, a, b);
	break; case 0b11'10: DoPairwise21<Functor, 4, 3>(out, a, b);
	break; case 0b11'11: DoPairwise21<Functor, 4, 4>(out, a, b);

	break; default: unreachable;
	}
}

} // End namespace hotia