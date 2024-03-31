#pragma once
#include <immintrin.h>

namespace hotia
{

void SimdSort(__m256d* out, const __m256d* arr, size_t num);

void Sort1(__m256d* out, const __m256d* arr);
void Sort2(__m256d* out, const __m256d* arr);
void Sort3(__m256d* out, const __m256d* arr);
void Sort4(__m256d* out, const __m256d* arr);
void Sort5(__m256d* out, const __m256d* arr);
void Sort6(__m256d* out, const __m256d* arr);
void Sort7(__m256d* out, const __m256d* arr);
void Sort8(__m256d* out, const __m256d* arr);
void Sort9(__m256d* out, const __m256d* arr);
void Sort10(__m256d* out, const __m256d* arr);
void Sort11(__m256d* out, const __m256d* arr);
void Sort12(__m256d* out, const __m256d* arr);
void Sort13(__m256d* out, const __m256d* arr);
void Sort14(__m256d* out, const __m256d* arr);
void Sort15(__m256d* out, const __m256d* arr);
void Sort16(__m256d* out, const __m256d* arr);

// Sort Sub 4
__m256d Sort2(__m256d x0);
__m256d Sort3(__m256d x0);
__m256d Sort4(__m256d x0);

template <size_t Num>
__m256d SortSub4(__m256d x0)
{
	if constexpr (Num == 1) return x0;
	if constexpr (Num == 2) return Sort2(x0);
	if constexpr (Num == 3) return Sort3(x0);
	if constexpr (Num == 4) return Sort4(x0);
}

} // End namespace hotia