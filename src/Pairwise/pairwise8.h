#pragma once
#include <array>
#include <immintrin.h>

#include "pairwise.h"
#include "../Utility/unreachable.h"

namespace hotia
{

template <typename Functor, size_t aNum, size_t bNum>
void DoPairwise8(__m256d* infsOut, __m256d* supsOut, __m256d aInfs, __m256d aSups, __m256d bInfs, __m256d bSups,
	__m256d aiVal, __m256d asVal, __m256d biVal, __m256d bsVal)
{
	constexpr auto controls = PairwisePermControls<aNum, bNum>();
	constexpr size_t numPacks = (aNum * bNum + 3) / 4;

	if constexpr (numPacks >= 1)
	{
		__m256d aInfsShuf = _mm256_permute4x64_pd(aInfs, controls[0].first);
		__m256d aSupsShuf = _mm256_permute4x64_pd(aSups, controls[0].first);
		__m256d bInfsShuf = _mm256_permute4x64_pd(bInfs, controls[0].second);
		__m256d bSupsShuf = _mm256_permute4x64_pd(bSups, controls[0].second);
		__m256d aiValShuf = _mm256_permute4x64_pd(aiVal, controls[0].first);
		__m256d asValShuf = _mm256_permute4x64_pd(asVal, controls[0].first);
		__m256d biValShuf = _mm256_permute4x64_pd(biVal, controls[0].second);
		__m256d bsValShuf = _mm256_permute4x64_pd(bsVal, controls[0].second);
		auto [newInf, newSup] = Functor{}(aInfsShuf, aSupsShuf, bInfsShuf, bSupsShuf, aiValShuf, asValShuf, biValShuf, bsValShuf);
		infsOut[0] = newInf;
		supsOut[0] = newSup;
	}
	if constexpr (numPacks >= 2)
	{
		__m256d aInfsShuf = _mm256_permute4x64_pd(aInfs, controls[1].first);
		__m256d aSupsShuf = _mm256_permute4x64_pd(aSups, controls[1].first);
		__m256d bInfsShuf = _mm256_permute4x64_pd(bInfs, controls[1].second);
		__m256d bSupsShuf = _mm256_permute4x64_pd(bSups, controls[1].second);
		__m256d aiValShuf = _mm256_permute4x64_pd(aiVal, controls[1].first);
		__m256d asValShuf = _mm256_permute4x64_pd(asVal, controls[1].first);
		__m256d biValShuf = _mm256_permute4x64_pd(biVal, controls[1].second);
		__m256d bsValShuf = _mm256_permute4x64_pd(bsVal, controls[1].second);
		auto [newInf, newSup] = Functor{}(aInfsShuf, aSupsShuf, bInfsShuf, bSupsShuf, aiValShuf, asValShuf, biValShuf, bsValShuf);
		infsOut[1] = newInf;
		supsOut[1] = newSup;
	}
	if constexpr (numPacks >= 3)
	{
		__m256d aInfsShuf = _mm256_permute4x64_pd(aInfs, controls[2].first);
		__m256d aSupsShuf = _mm256_permute4x64_pd(aSups, controls[2].first);
		__m256d bInfsShuf = _mm256_permute4x64_pd(bInfs, controls[2].second);
		__m256d bSupsShuf = _mm256_permute4x64_pd(bSups, controls[2].second);
		__m256d aiValShuf = _mm256_permute4x64_pd(aiVal, controls[2].first);
		__m256d asValShuf = _mm256_permute4x64_pd(asVal, controls[2].first);
		__m256d biValShuf = _mm256_permute4x64_pd(biVal, controls[2].second);
		__m256d bsValShuf = _mm256_permute4x64_pd(bsVal, controls[2].second);
		auto [newInf, newSup] = Functor{}(aInfsShuf, aSupsShuf, bInfsShuf, bSupsShuf, aiValShuf, asValShuf, biValShuf, bsValShuf);
		infsOut[2] = newInf;
		supsOut[2] = newSup;
	}
	if constexpr (numPacks >= 4)
	{
		__m256d aInfsShuf = _mm256_permute4x64_pd(aInfs, controls[3].first);
		__m256d aSupsShuf = _mm256_permute4x64_pd(aSups, controls[3].first);
		__m256d bInfsShuf = _mm256_permute4x64_pd(bInfs, controls[3].second);
		__m256d bSupsShuf = _mm256_permute4x64_pd(bSups, controls[3].second);
		__m256d aiValShuf = _mm256_permute4x64_pd(aiVal, controls[3].first);
		__m256d asValShuf = _mm256_permute4x64_pd(asVal, controls[3].first);
		__m256d biValShuf = _mm256_permute4x64_pd(biVal, controls[3].second);
		__m256d bsValShuf = _mm256_permute4x64_pd(bsVal, controls[3].second);
		auto [newInf, newSup] = Functor{}(aInfsShuf, aSupsShuf, bInfsShuf, bSupsShuf, aiValShuf, asValShuf, biValShuf, bsValShuf);
		infsOut[3] = newInf;
		supsOut[3] = newSup;
	}
}

template <typename Functor>
void Pairwise8(__m256d* infsOut, __m256d* supsOut, __m256d aInfs, __m256d aSups, __m256d bInfs, __m256d bSups,
	__m256d aiVal, __m256d asVal, __m256d biVal, __m256d bsVal, size_t aNum, size_t bNum)
{
	size_t nums = (bNum - 1) + (aNum - 1) * 4;

	switch (nums)
	{
	break; case 0b00'00: DoPairwise8<Functor, 1, 1>(infsOut, supsOut, aInfs, aSups, bInfs, bSups, aiVal, asVal, biVal, bsVal);
	break; case 0b00'01: DoPairwise8<Functor, 1, 2>(infsOut, supsOut, aInfs, aSups, bInfs, bSups, aiVal, asVal, biVal, bsVal);
	break; case 0b00'10: DoPairwise8<Functor, 1, 3>(infsOut, supsOut, aInfs, aSups, bInfs, bSups, aiVal, asVal, biVal, bsVal);
	break; case 0b00'11: DoPairwise8<Functor, 1, 4>(infsOut, supsOut, aInfs, aSups, bInfs, bSups, aiVal, asVal, biVal, bsVal);

	break; case 0b01'00: DoPairwise8<Functor, 2, 1>(infsOut, supsOut, aInfs, aSups, bInfs, bSups, aiVal, asVal, biVal, bsVal);
	break; case 0b01'01: DoPairwise8<Functor, 2, 2>(infsOut, supsOut, aInfs, aSups, bInfs, bSups, aiVal, asVal, biVal, bsVal);
	break; case 0b01'10: DoPairwise8<Functor, 2, 3>(infsOut, supsOut, aInfs, aSups, bInfs, bSups, aiVal, asVal, biVal, bsVal);
	break; case 0b01'11: DoPairwise8<Functor, 2, 4>(infsOut, supsOut, aInfs, aSups, bInfs, bSups, aiVal, asVal, biVal, bsVal);

	break; case 0b10'00: DoPairwise8<Functor, 3, 1>(infsOut, supsOut, aInfs, aSups, bInfs, bSups, aiVal, asVal, biVal, bsVal);
	break; case 0b10'01: DoPairwise8<Functor, 3, 2>(infsOut, supsOut, aInfs, aSups, bInfs, bSups, aiVal, asVal, biVal, bsVal);
	break; case 0b10'10: DoPairwise8<Functor, 3, 3>(infsOut, supsOut, aInfs, aSups, bInfs, bSups, aiVal, asVal, biVal, bsVal);
	break; case 0b10'11: DoPairwise8<Functor, 3, 4>(infsOut, supsOut, aInfs, aSups, bInfs, bSups, aiVal, asVal, biVal, bsVal);

	break; case 0b11'00: DoPairwise8<Functor, 4, 1>(infsOut, supsOut, aInfs, aSups, bInfs, bSups, aiVal, asVal, biVal, bsVal);
	break; case 0b11'01: DoPairwise8<Functor, 4, 2>(infsOut, supsOut, aInfs, aSups, bInfs, bSups, aiVal, asVal, biVal, bsVal);
	break; case 0b11'10: DoPairwise8<Functor, 4, 3>(infsOut, supsOut, aInfs, aSups, bInfs, bSups, aiVal, asVal, biVal, bsVal);
	break; case 0b11'11: DoPairwise8<Functor, 4, 4>(infsOut, supsOut, aInfs, aSups, bInfs, bSups, aiVal, asVal, biVal, bsVal);

	break; default: unreachable;
	}
}

} // End namespace hotia