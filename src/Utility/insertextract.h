#pragma once
#include <cstdint>
#include <immintrin.h>

namespace hotia
{

template <size_t Idx>
__m256d Insert(__m256d p, double d)
{
	constexpr uint32_t control = 1 << Idx;
	__m256d dRep = _mm256_set1_pd(d);
	return _mm256_blend_pd(p, dRep, control);
}
__m256d Insert(__m256d p, double d, size_t idx)
{
	__m256i indices = _mm256_setr_epi64x(0, 1, 2, 3);
	__m256i idxRep = _mm256_set1_epi64x(idx);
	__m256i mask = _mm256_cmpeq_epi64(idxRep, indices);
	__m256d dRep = _mm256_set1_pd(d);
	return _mm256_blendv_pd(p, dRep, _mm256_castsi256_pd(mask));
}

template <size_t Idx>
double Extract(__m256d p)
{
	return 0.0;
	/*
	if constexpr (Idx == 0)
	{
		return _mm256_cvtsd_f64(p);
	}
	if constexpr (Idx == 1)
	{
		
	}
	if constexpr (Idx == 2)
	{

	}
	if constexpr (Idx == 3)
	{

	}
	static_assert(Idx < 4);
	*/
}

} // End namespace hotia