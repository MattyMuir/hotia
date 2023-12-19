#pragma once
#include <utility>
#include <array>
#include <tuple>
#include <immintrin.h>

struct PackPair
{
	__m256d first, second;
};

namespace hotia
{

PackPair SimdMultiply(__m256d aInfs, __m256d aSups, __m256d bInfs, __m256d bSups);

template <size_t aNum, size_t bNum>
consteval std::array<std::pair<int32_t, int32_t>, 4> GetPermControls()
{
	std::array<std::pair<int32_t, int32_t>, 4> ret{ { { 0, 0 }, { 0, 0 }, { 0, 0 }, { 0, 0 } } };

	size_t idx = 0;
	for (size_t aIdx = 0; aIdx < aNum; aIdx++)
	{
		for (size_t bIdx = 0; bIdx < bNum; bIdx++)
		{
			ret[idx / 4].first |= (aIdx << ((idx % 4) * 2));
			ret[idx / 4].second |= (bIdx << ((idx % 4) * 2));
			idx++;
		}
	}

	return ret;
}

template <size_t aNum, size_t bNum>
void DoPairwiseMultiply(__m256d* infsOut, __m256d* supsOut,
	__m256d aInfs, __m256d aSups, __m256d bInfs, __m256d bSups)
{
	constexpr auto controls = GetPermControls<aNum, bNum>();
	constexpr size_t numPacks = (aNum * bNum + 3) / 4;

	if constexpr (numPacks >= 1)
	{
		__m256d aInfsShuf = _mm256_permute4x64_pd(aInfs, controls[0].first);
		__m256d aSupsShuf = _mm256_permute4x64_pd(aSups, controls[0].first);
		__m256d bInfsShuf = _mm256_permute4x64_pd(bInfs, controls[0].second);
		__m256d bSupsShuf = _mm256_permute4x64_pd(bSups, controls[0].second);
		auto[newInf, newSup] = SimdMultiply(aInfsShuf, aSupsShuf, bInfsShuf, bSupsShuf);
		infsOut[0] = newInf;
		supsOut[0] = newSup;
	}
	if constexpr (numPacks >= 2)
	{
		__m256d aInfsShuf = _mm256_permute4x64_pd(aInfs, controls[1].first);
		__m256d aSupsShuf = _mm256_permute4x64_pd(aSups, controls[1].first);
		__m256d bInfsShuf = _mm256_permute4x64_pd(bInfs, controls[1].second);
		__m256d bSupsShuf = _mm256_permute4x64_pd(bSups, controls[1].second);
		auto [newInf, newSup] = SimdMultiply(aInfsShuf, aSupsShuf, bInfsShuf, bSupsShuf);
		infsOut[1] = newInf;
		supsOut[1] = newSup;
	}
	if constexpr (numPacks >= 3)
	{
		__m256d aInfsShuf = _mm256_permute4x64_pd(aInfs, controls[2].first);
		__m256d aSupsShuf = _mm256_permute4x64_pd(aSups, controls[2].first);
		__m256d bInfsShuf = _mm256_permute4x64_pd(bInfs, controls[2].second);
		__m256d bSupsShuf = _mm256_permute4x64_pd(bSups, controls[2].second);
		auto [newInf, newSup] = SimdMultiply(aInfsShuf, aSupsShuf, bInfsShuf, bSupsShuf);
		infsOut[2] = newInf;
		supsOut[2] = newSup;
	}
	if constexpr (numPacks >= 4)
	{
		__m256d aInfsShuf = _mm256_permute4x64_pd(aInfs, controls[3].first);
		__m256d aSupsShuf = _mm256_permute4x64_pd(aSups, controls[3].first);
		__m256d bInfsShuf = _mm256_permute4x64_pd(bInfs, controls[3].second);
		__m256d bSupsShuf = _mm256_permute4x64_pd(bSups, controls[3].second);
		auto [newInf, newSup] = SimdMultiply(aInfsShuf, aSupsShuf, bInfsShuf, bSupsShuf);
		infsOut[3] = newInf;
		supsOut[3] = newSup;
	}
}

void PairwiseMultiply(__m256d* infsOut, __m256d* supsOut,
	__m256d aInfs, __m256d aSups, __m256d bInfs, __m256d bSups, size_t aNum, size_t bNum);

} // End namespace hotia