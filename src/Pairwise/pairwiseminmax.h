#pragma once
#include <utility>
#include <tuple>
#include <limits>
#include <immintrin.h>

#include "../Utility/unreachable.h"
#include "../Utility/horizontal.h"
#include "permcontrols.h"

namespace hotia
{

template <typename Functor, size_t aNum, size_t bNum>
std::pair<double, double> DoPairwiseMinMax(__m256d aInfs, __m256d aSups, __m256d bInfs, __m256d bSups)
{
	static constexpr double Infinity = std::numeric_limits<double>::infinity();
	constexpr auto controls = PairwisePermControls<aNum, bNum>();
	constexpr size_t numVals = aNum * bNum;
	constexpr size_t numPacks = (numVals + 3) / 4;

	__m256d mins, maxs;

	if constexpr (numPacks >= 1)
	{
		__m256d aInfsShuf = _mm256_permute4x64_pd(aInfs, controls[0].first);
		__m256d aSupsShuf = _mm256_permute4x64_pd(aSups, controls[0].first);
		__m256d bInfsShuf = _mm256_permute4x64_pd(bInfs, controls[0].second);
		__m256d bSupsShuf = _mm256_permute4x64_pd(bSups, controls[0].second);
		auto [newMin, newMax] = Functor{}(aInfsShuf, aSupsShuf, bInfsShuf, bSupsShuf);

		if constexpr (numPacks == 1 && numVals != 4) // Blending required
		{
			constexpr uint32_t mask = (1 << (numVals % 4)) - 1;
			newMin = _mm256_blend_pd(_mm256_set1_pd(Infinity), newMin, mask);
			newMax = _mm256_blend_pd(_mm256_set1_pd(-Infinity), newMax, mask);
		}

		mins = newMin;
		maxs = newMax;
	}
	if constexpr (numPacks >= 2)
	{
		__m256d aInfsShuf = _mm256_permute4x64_pd(aInfs, controls[1].first);
		__m256d aSupsShuf = _mm256_permute4x64_pd(aSups, controls[1].first);
		__m256d bInfsShuf = _mm256_permute4x64_pd(bInfs, controls[1].second);
		__m256d bSupsShuf = _mm256_permute4x64_pd(bSups, controls[1].second);
		auto [newMin, newMax] = Functor{}(aInfsShuf, aSupsShuf, bInfsShuf, bSupsShuf);

		if constexpr (numPacks == 2 && numVals != 8) // Blending required
		{
			constexpr uint32_t mask = (1 << (numVals % 4)) - 1;
			newMin = _mm256_blend_pd(_mm256_set1_pd(Infinity), newMin, mask);
			newMax = _mm256_blend_pd(_mm256_set1_pd(-Infinity), newMax, mask);
		}

		mins = _mm256_min_pd(mins, newMin);
		maxs = _mm256_max_pd(maxs, newMax);
	}
	if constexpr (numPacks >= 3)
	{
		__m256d aInfsShuf = _mm256_permute4x64_pd(aInfs, controls[2].first);
		__m256d aSupsShuf = _mm256_permute4x64_pd(aSups, controls[2].first);
		__m256d bInfsShuf = _mm256_permute4x64_pd(bInfs, controls[2].second);
		__m256d bSupsShuf = _mm256_permute4x64_pd(bSups, controls[2].second);
		auto [newMin, newMax] = Functor{}(aInfsShuf, aSupsShuf, bInfsShuf, bSupsShuf);

		if constexpr (numPacks == 3 && numVals != 12) // Blending required
		{
			constexpr uint32_t mask = (1 << (numVals % 4)) - 1;
			newMin = _mm256_blend_pd(_mm256_set1_pd(Infinity), newMin, mask);
			newMax = _mm256_blend_pd(_mm256_set1_pd(-Infinity), newMax, mask);
		}
		mins = _mm256_min_pd(mins, newMin);
		maxs = _mm256_max_pd(maxs, newMax);
	}
	if constexpr (numPacks >= 4)
	{
		__m256d aInfsShuf = _mm256_permute4x64_pd(aInfs, controls[3].first);
		__m256d aSupsShuf = _mm256_permute4x64_pd(aSups, controls[3].first);
		__m256d bInfsShuf = _mm256_permute4x64_pd(bInfs, controls[3].second);
		__m256d bSupsShuf = _mm256_permute4x64_pd(bSups, controls[3].second);
		auto [newMin, newMax] = Functor{}(aInfsShuf, aSupsShuf, bInfsShuf, bSupsShuf);

		// Is final pack
		if constexpr (numVals != 16) // Blending required
		{
			constexpr uint32_t mask = (1 << (numVals % 4)) - 1;
			newMin = _mm256_blend_pd(_mm256_set1_pd(Infinity), newMin, mask);
			newMax = _mm256_blend_pd(_mm256_set1_pd(-Infinity), newMax, mask);
		}

		mins = _mm256_min_pd(mins, newMin);
		maxs = _mm256_max_pd(maxs, newMax);
	}

	return { HMin(mins), HMax(maxs) };
}

template <typename Functor>
std::pair<double, double> PairwiseMinMax(__m256d aInfs, __m256d aSups, __m256d bInfs, __m256d bSups, size_t aNum, size_t bNum)
{
	size_t nums = (bNum - 1) + (aNum - 1) * 4;

	switch (nums)
	{
	case 0b00'00: return DoPairwiseMinMax<Functor, 1, 1>(aInfs, aSups, bInfs, bSups);
	case 0b00'01: return DoPairwiseMinMax<Functor, 1, 2>(aInfs, aSups, bInfs, bSups);
	case 0b00'10: return DoPairwiseMinMax<Functor, 1, 3>(aInfs, aSups, bInfs, bSups);
	case 0b00'11: return DoPairwiseMinMax<Functor, 1, 4>(aInfs, aSups, bInfs, bSups);

	case 0b01'00: return DoPairwiseMinMax<Functor, 2, 1>(aInfs, aSups, bInfs, bSups);
	case 0b01'01: return DoPairwiseMinMax<Functor, 2, 2>(aInfs, aSups, bInfs, bSups);
	case 0b01'10: return DoPairwiseMinMax<Functor, 2, 3>(aInfs, aSups, bInfs, bSups);
	case 0b01'11: return DoPairwiseMinMax<Functor, 2, 4>(aInfs, aSups, bInfs, bSups);

	case 0b10'00: return DoPairwiseMinMax<Functor, 3, 1>(aInfs, aSups, bInfs, bSups);
	case 0b10'01: return DoPairwiseMinMax<Functor, 3, 2>(aInfs, aSups, bInfs, bSups);
	case 0b10'10: return DoPairwiseMinMax<Functor, 3, 3>(aInfs, aSups, bInfs, bSups);
	case 0b10'11: return DoPairwiseMinMax<Functor, 3, 4>(aInfs, aSups, bInfs, bSups);

	case 0b11'00: return DoPairwiseMinMax<Functor, 4, 1>(aInfs, aSups, bInfs, bSups);
	case 0b11'01: return DoPairwiseMinMax<Functor, 4, 2>(aInfs, aSups, bInfs, bSups);
	case 0b11'10: return DoPairwiseMinMax<Functor, 4, 3>(aInfs, aSups, bInfs, bSups);
	case 0b11'11: return DoPairwiseMinMax<Functor, 4, 4>(aInfs, aSups, bInfs, bSups);

	default: unreachable;
	}
}

} // End namespace hotia